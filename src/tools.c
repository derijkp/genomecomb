/* #define DEBUG 1 */

#ifndef TOOLS_LOADED
#define TOOLS_LOADED 1

#define _FILE_OFFSET_BITS 64

#define _GNU_SOURCE
#include "cg.h"
#include <stdio.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#include <errno.h>
#include <stdint.h>
#include <ctype.h>
#include <unistd.h>
#include "tools.h"
#include "debug.h"

void DStringInit(DString *dstring) {
	dstring->memsize = DSTRING_STATICLEN-1;
	dstring->size = 0;
	dstring->string = dstring->staticspace;
	dstring->string[0]='\0';
}

DString *DStringNew() {
	DString *dstring = (DString *)malloc(sizeof(DString));
	DStringInit(dstring);
	return dstring;
}

static DString empty_dstring;

DString *DStringEmtpy() {
	DStringInit(&empty_dstring);
	return &empty_dstring;
}

void DStringClear(DString *dstring) {
	if (dstring->string != dstring->staticspace && dstring->memsize != -1) {
		free(dstring->string);
		dstring->string = dstring->staticspace;
	}
	dstring->memsize = DSTRING_STATICLEN;
	dstring->size = 0;
	dstring->staticspace[0]='\0';
}

void DStringDestroy(DString *dstring) {
	if (dstring == NULL) return;
	if (dstring == &empty_dstring) return;
	DStringClear(dstring);
	free(dstring);
}

void DStringSetSize(DString *dstring, int size) {
	int ssize = dstring->size;
	if (ssize > size) {ssize = size;}
	size++;
	if (dstring->memsize < size) {
		if (dstring->string == dstring->staticspace) {
			dstring->string = (char *)malloc(size);
			strncpy(dstring->string,dstring->staticspace,ssize);
			dstring->string[ssize] = '\0';
		} else if (dstring->memsize == -1) {
			char *temp;
			temp = (char *)malloc(size);
			strncpy(temp,dstring->string,ssize);
			dstring->string = temp;
			dstring->string[ssize] = '\0';
		} else {
			dstring->string = (char *)realloc(dstring->string,size);
		}
		dstring->memsize = size;
	}
}

void DStringSet(DString *dstring, char *string) {
	int size = strlen(string);
	DStringSetSize(dstring,size);
	strncpy(dstring->string,string,size+1);
	dstring->size = size;
}

void DStringSetS(DString *dstring, char *string, int size) {
	DStringSetSize(dstring,size);
	strncpy(dstring->string,string,size+1);
	dstring->string[size] = '\0';
	dstring->size = size;
}

void DStringCopy(DString *dest, DString *src) {
	if (src == NULL) {
		dest->string[0] = '\0';
		dest->size = 0;
	} else {
		DStringSetSize(dest,src->size);
		strncpy(dest->string,src->string,src->size+1);
		dest->size = src->size;
	}
}

void DStringputs(DString *string,FILE *f) {
	char *cur;
	int size;
	if (string == NULL) return;
	cur = string->string;
	size = string->size;
	if (size > 0) {
		while(size--) {putc_unlocked(*cur++,f);}
	}
}

void DStringArrayPuts(DStringArray *array,char *join,FILE *f) {
	char *cur;
	int size=strlen(join),pos=0,count;
	if (array->size == 0) return;
	DStringputs(array->data+0,f);
	for(pos = 1; pos < array->size ; pos++) {
		cur = join; count = size;
		while(count--) {putc_unlocked(*cur++,f);}
		DStringputs(array->data+pos,f);
	}
}

void charputs(char *cur, int size,FILE *f) {
	if (size > 0) {
		while(size--) {putc_unlocked(*cur++,stdout);}
	}
}

void DStringPrintf(DString *dstring, char *format, ...) {
	va_list args;
	int size;
	va_start(args, format);
	size = vsnprintf(NULL,0, format, args);
	va_end(args);
	DStringSetSize(dstring,dstring->size+size);
	va_start(args, format);
	vsprintf(dstring->string+dstring->size, format, args);
	dstring->size += size;
	va_end(args);
}

DString *DStringNewFromChar(char *string) {
	DString *dstring = DStringNew();
	DStringSet(dstring,string);
	return dstring;
}

DString *DStringNewFromCharS(char *string, int size) {
	DString *dstring = DStringNew();
	DStringSetS(dstring,string,size);
	return dstring;
}

DString *DStringDup(DString *dstring) {
	DString *result = DStringNew();
	DStringSetS(result,dstring->string,dstring->size);
	return result;
}

DString *DStringNewFromInt(int i) {
	DString *dstring = DStringNew();
	int size=snprintf(NULL,0,"%d",i);
	DStringSetSize(dstring,size);
	sprintf(dstring->string,"%d",i);
	return dstring;
}

/* 
    "natural" sort order: deals with mixed alphabetic and numbers
    =============================================================

    Both strings are split (each independently, using the same rules) into a series of
    tokens, which are compared one by one; the first token that differs decides.
    Because the tokenization of a string does not depend on the other string, and
    the tokens have a fixed (total) order, the resulting sort order is consistent
    (transitive): if a < b and b < c, then a < c.

    Tokens are
    - end of string (sorts before everything)
    - single characters (text): compared case insensitive in the order given by
      char_reorder (e.g. letters sort as A a B b ..., * sorts last)
    - numbers:
      * "full" numbers can only start at the start of the string or after a blank
        (space, tab, newline): optional sign (+ or -, directly followed by a digit),
        digits, optional decimals (. followed by digits), optional scientific notation
        (e or E, optional sign, digits). A number also takes one following ., -
        or + as a trailing character (e.g. "1.", the second . in "1.1.1", "10-2")
      * embedded numbers (anywhere else, e.g. the 10 in a10 or v1.10) are
        sequences of digits, optionally preceded by - or + (. and e are text there);
        the sign only groups them: a-1 < a-2 < a-10 < a1 < a10 < a+1 < a+10

    Comparing two numbers:
    - by value: exact, except that if one of them is in scientific notation, both
      are compared as doubles (as before: very large exponents are inf, very small
      ones 0; e.g. hexadecimal ids such as 340e8462 or 0994940e-8245)
    - if the values are equal, by how the number is written (representation):
      integer < decimal < scientific notation (for negative numbers inverted);
      within the same class by the representation without sign and leading
      zeros, compared character by character (e.g. 1.0 < 1.00, 10e-1 < 1e0 < 1e00 < 1e+0)
    - then by leading zeros: more zeros first (e.g. 001 < 01 < 1), except for
      numbers with a + sign
    - a trailing . is part of the representation (1 < 1. < 1.0, -1.0 < -1. < -1)
      and so is compared before leading zeros (1 < 001.txt); a trailing - or +
      only after leading zeros (01-2 < 1 < 1-2 < 1+2; inverted for negative numbers)
    - the + sign (and leading zeros of numbers with a + sign) only count if the
      rest of the string is equal: 1 < +001 < +01 < +1 < 1a < +1a
    - value 0: - < no sign < +; unsigned zeros (e.g. 0, 00, 0.0, 0e5): more leading
      zeros first, then the first different character (within the numbers)
      decides; this keeps (e.g. hexadecimal) ids such as 00e5d5d6 < 00f12345 <
      0a12bc34 < 0e54d83c < 0e6a0000 in (mostly) lexical order

    Comparing a number with a character:
    end of string, blanks (and control characters) sort before numbers,
    numbers sort before all other characters (e.g. a1 < a! < a-a < aa)

    Case is only taken into account if there is no other difference between the
    strings: uppercase sorts before lowercase; if there are several case
    differences, the last one decides.

    (Characters with code >= 127 sort after all others, by code.)
 */

#define UCHAR(c) ((unsigned char) (c))
#define BLANK(char) (*(char) == ' ' || *(char) == '\t' || *(char) == '\n')

/*
	set list [list { } ! \" \# $ % & \' ( ) * + , - . / 0 1 2 3 4 5 6 7 8 9 : \; < = > ? @ A B C D E F G H I J K L M N O P Q R S T U V W X Y Z \[ \\ \] ^ _ ` a b c d e f g h i j k l m n o p q r s t u v w x y z \{ | \} ~]
	set rlist [list { } ! \" \# $ % & \' ( ) , - . / 0 1 2 3 4 5 6 7 8 9 + : \; < = > ? @ A a B b C c D d E e F f G g H h I i J j K k L l M m N n O o P p Q q R r S s T t U u V v W w X x Y y Z z \[ \\ \] ^ _ ` \{ | \} ~ *]

	set cor [lmath_calc [list_cor $rlist $list] + 32]
	set temp [list_concat [list_fill 32 0 1] $cor]
	join $temp ,
*/

/*
	changes in order from ascii
	* sorts after everything except control+space, then -
	+ sorts after numbers
	letters sort as as A a B b ...
	chars between upper and lowercase letters moved to after letters
*/
const int char_reorder[] = {0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,126,56,42,43,44,45,46,47,48,49,50,51,52,53,54,55,57,58,59,60,61,62,63,64,66,68,70,72,74,76,78,80,82,84,86,88,90,92,94,96,98,100,102,104,106,108,110,112,114,116,117,118,119,120,121,65,67,69,71,73,75,77,79,81,83,85,87,89,91,93,95,97,99,101,103,105,107,109,111,113,115,122,123,124,125};

int naturalcompare_diff(int left,int right) {
	if (left == right) {
		return 0;
	} else {
		if (left >= 0 && left < 127) {left = char_reorder[left];}
		if (right >= 0 && right < 127) {right = char_reorder[right];}
		return left - right;
	}
}

/* sort rank of a character (case insensitive); 0 (end of string) gives -1 */
static inline int nat_rank(int c) {
	if (c == 0) return -1;
	if (c >= 'a' && c <= 'z') {c -= 32;}
	if (c < 127) {return char_reorder[c];}
	return c;
}

#define NAT_END 0
#define NAT_CHAR 1
#define NAT_NUM 2

typedef struct NatToken {
	int type;
	int start,end;   /* extent of the token in the string */
	int c;           /* character (NAT_CHAR) */
	/* numbers */
	int full;        /* full number (sign, decimals, scientific notation) or embedded (only digits) */
	int neg,plus;    /* sign */
	int zeros;       /* number of leading zeros (excluding a single 0 before . or e or at the end) */
	int ipos,ilen;   /* integer digits without leading zeros (ilen 0 if integer part is 0) */
	int fpos,flen;   /* decimal digits (flen 0 if none) */
	int trail;       /* trailing character (., - or +) directly after a full number, 0 if none */
	int exp;         /* has exponent (scientific notation) */
	int epos,elen;   /* exponent digits */
	int esignpos;    /* position of exponent sign, -1 if none */
	int eneg;        /* exponent is negative */
	int iszero;      /* value is 0 */
} NatToken;

/* character at pos, 0 if beyond the end */
static inline int nat_char(const char *s, int len, int pos) {
	if (pos >= len) return 0;
	return UCHAR(s[pos]);
}

static inline int nat_isdigit(int c) {return (c >= '0' && c <= '9');}

/* get the token starting at pos in string s (length len) */
static void nat_gettoken(const char *s, int len, int pos, NatToken *t) {
	int c = nat_char(s,len,pos), p, i;
	t->start = pos;
	if (c == 0) {
		t->type = NAT_END; t->end = pos; return;
	}
	t->full = (pos == 0 || BLANK(s+pos-1));
	p = pos;
	t->neg = 0; t->plus = 0;
	if ((c == '-' || c == '+') && nat_isdigit(nat_char(s,len,pos+1))) {
		if (c == '-') {t->neg = 1;} else {t->plus = 1;}
		p++;
	} else if (!nat_isdigit(c)) {
		t->type = NAT_CHAR; t->c = c; t->end = pos+1; return;
	}
	t->type = NAT_NUM;
	/* integer digits */
	t->zeros = 0;
	while (nat_char(s,len,p) == '0') {t->zeros++; p++;}
	t->ipos = p;
	while (nat_isdigit(nat_char(s,len,p))) {p++;}
	t->ilen = p - t->ipos;
	if (t->ilen == 0) {t->zeros--;} /* integer part 0: last zero is not a leading zero */
	t->fpos = p; t->flen = 0; t->trail = 0;
	t->exp = 0; t->epos = p; t->elen = 0; t->esignpos = -1; t->eneg = 0;
	if (t->full) {
		if (nat_char(s,len,p) == '.' && nat_isdigit(nat_char(s,len,p+1))) {
			p++;
			t->fpos = p;
			while (nat_isdigit(nat_char(s,len,p))) {p++;}
			t->flen = p - t->fpos;
		}
		c = nat_char(s,len,p);
		if (c == 'e' || c == 'E') {
			int ep = p+1;
			c = nat_char(s,len,ep);
			if (c == '-' || c == '+') {ep++;}
			if (nat_isdigit(nat_char(s,len,ep))) {
				t->exp = 1;
				if (c == '-' || c == '+') {
					t->esignpos = p+1;
					if (c == '-') t->eneg = 1;
				}
				t->epos = ep;
				while (nat_isdigit(nat_char(s,len,ep))) {ep++;}
				t->elen = ep - t->epos;
				p = ep;
			}
		}
		c = nat_char(s,len,p);
		if (c == '.' || c == '-' || c == '+') {
			/* trailing ., - or + (e.g. 1.1.1, -10-2, 1.): the number "is longer" */
			t->trail = c; p++;
		}
	}
	t->end = p;
	t->iszero = 1;
	if (t->ilen) {
		t->iszero = 0;
	} else {
		for (i = 0 ; i < t->flen ; i++) {
			if (s[t->fpos+i] != '0') {t->iszero = 0; break;}
		}
	}
}

/* exponent of a number token as a (clamped) value */
static long long nat_expvalue(const char *s, NatToken *t) {
	long long e = 0;
	int i = 0;
	if (!t->exp) return 0;
	while (i < t->elen && s[t->epos+i] == '0') {i++;}
	if (t->elen - i > 15) {
		e = 1000000000000000LL;
	} else {
		for (; i < t->elen ; i++) {e = e*10 + (s[t->epos+i]-'0');}
	}
	return t->eneg ? -e : e;
}

/* k-th significant digit of number (from the first nonzero digit), '0' if beyond the digits */
static inline int nat_sigdigit(const char *s, NatToken *t, int skip, int k) {
	if (t->ilen) {
		if (k < t->ilen) return s[t->ipos+k];
		k -= t->ilen;
		if (k < t->flen) return s[t->fpos+k];
		return '0';
	} else {
		k += skip;
		if (k < t->flen) return s[t->fpos+k];
		return '0';
	}
}

/*
	value of a number token as a double (via a normalized representation with
	at most 40 significant digits, so it does not need a copy of a long number)
*/
static double nat_double(const char *s, NatToken *t, long long mag, int skip, int ndigits) {
	char buffer[80];
	int k, n = 0;
	if (ndigits <= 0) return 0.0;
	if (t->neg) buffer[n++] = '-';
	buffer[n++] = '0'; buffer[n++] = '.';
	for (k = 0 ; k < ndigits && k < 40 ; k++) {
		buffer[n++] = nat_sigdigit(s,t,skip,k);
	}
	if (mag > 100000) mag = 100000;
	if (mag < -100000) mag = -100000;
	sprintf(buffer+n,"e%lld",mag);
	return strtod(buffer,NULL);
}

/* significant digits of a number: skip (leading zeros in decimals), number of digits, magnitude */
static void nat_sigdigits(const char *s, NatToken *t, int *skip, int *ndigits, long long *mag) {
	int sk = 0;
	if (!t->ilen) {while (sk < t->flen && s[t->fpos+sk] == '0') sk++;}
	*skip = sk;
	*ndigits = t->ilen ? t->ilen + t->flen : t->flen - sk;
	*mag = (t->ilen ? t->ilen : -sk) + nat_expvalue(s,t);
}

/* 
	value is 0; numbers in scientific notation are taken as a double (as before):
	they are 0 if the value underflows (e.g. hexadecimal ids such as 0994940e-8245)
*/
static int nat_iszero(const char *s, NatToken *t) {
	int skip, ndigits;
	long long mag;
	if (t->iszero) return 1;
	if (!t->exp) return 0;
	nat_sigdigits(s,t,&skip,&ndigits,&mag);
	return (nat_double(s,t,mag,skip,ndigits) == 0.0);
}

/* compare integer values of embedded numbers (ignoring sign) */
static int nat_cmpabsint(const char *a, NatToken *x, const char *b, NatToken *y) {
	int k;
	if (x->ilen != y->ilen) return (x->ilen < y->ilen) ? -1 : 1;
	for (k = 0 ; k < x->ilen ; k++) {
		if (a[x->ipos+k] != b[y->ipos+k]) return (a[x->ipos+k] < b[y->ipos+k]) ? -1 : 1;
	}
	return 0;
}

/*
	compare values of 2 (full) numbers
	numbers without scientific notation are compared exactly; if one of them uses
	scientific notation, they are compared as doubles (as before, which keeps e.g.
	hexadecimal ids with large exponents such as 340e8462 in (mostly) lexical order)
*/
static int nat_cmpvalue(const char *a, NatToken *x, const char *b, NatToken *y) {
	long long magx,magy;
	int skipx, skipy, nx, ny, n, k, cx, cy, sx, sy, result;
	nat_sigdigits(a,x,&skipx,&nx,&magx);
	nat_sigdigits(b,y,&skipy,&ny,&magy);
	if ((x->exp || y->exp)
		&& !((x->iszero || (nx <= 15 && magx < 300 && magx > -300))
			&& (y->iszero || (ny <= 15 && magy < 300 && magy > -300)))
	) {
		/* (if both have at most 15 significant digits and are within the double range,
		   the exact comparison below gives the same result, and is faster) */
		double dx = nat_double(a,x,magx,skipx,nx);
		double dy = nat_double(b,y,magy,skipy,ny);
		if (dx < dy) return -1;
		if (dx > dy) return 1;
		return 0;
	}
	sx = x->iszero ? 0 : (x->neg ? -1 : 1);
	sy = y->iszero ? 0 : (y->neg ? -1 : 1);
	if (sx != sy) return (sx < sy) ? -1 : 1;
	if (sx == 0) return 0;
	result = 0;
	if (magx != magy) {
		result = (magx < magy) ? -1 : 1;
	} else {
		n = (nx > ny) ? nx : ny;
		for (k = 0 ; k < n ; k++) {
			cx = nat_sigdigit(a,x,skipx,k);
			cy = nat_sigdigit(b,y,skipy,k);
			if (cx != cy) {result = (cx < cy) ? -1 : 1; break;}
		}
	}
	return (sx < 0) ? -result : result;
}

/* 
	k-th character of the representation of a number without sign and leading zeros
	(e.g. 1.0e+5 for -001.0e+5), 0 if beyond the end
*/
static int nat_repchar(const char *s, NatToken *t, int k) {
	int il = t->ilen ? t->ilen : 1;
	if (k < il) return t->ilen ? s[t->ipos+k] : '0';
	k -= il;
	if (t->flen) {
		if (k == 0) return '.';
		k--;
		if (k < t->flen) return s[t->fpos+k];
		k -= t->flen;
	}
	if (t->exp) {
		if (k == 0) return 'e';
		k--;
		if (t->esignpos != -1) {
			if (k == 0) return s[t->esignpos];
			k--;
		}
		if (k < t->elen) return s[t->epos+k];
		k -= t->elen;
	}
	/* a trailing . is part of the representation (1 < 1.), a trailing - or + is not */
	if (t->trail == '.' && k == 0) return '.';
	return 0;
}

/* compare representation of numbers with the same value */
static int nat_cmprep(const char *a, NatToken *x, const char *b, NatToken *y) {
	int classx = x->exp ? 2 : (x->flen ? 1 : 0);
	int classy = y->exp ? 2 : (y->flen ? 1 : 0);
	int k, cx, cy;
	if (classx != classy) return (classx < classy) ? -1 : 1;
	k = 0;
	while (1) {
		cx = nat_repchar(a,x,k);
		cy = nat_repchar(b,y,k);
		if (cx != cy) {
			cx = nat_rank(cx); cy = nat_rank(cy);
			if (cx != cy) return (cx < cy) ? -1 : 1;
		}
		if (cx == 0) return 0;
		k++;
	}
}

/*
	rank of the character at pos for the lexical comparison of unsigned 0 numbers:
	within the number token t the normal character rank (*2); beyond it (the
	remainder of the shorter number) according to the sort order of what starts
	there: end < blanks < number < other characters, which keeps this consistent
	with the token by token comparison of the remainders
*/
static int nat_lexrank(const char *s, int len, NatToken *t, int pos) {
	int c = nat_char(s,len,pos);
	if (pos < t->end) return 2*nat_rank(c);
	if (c == 0) return -2;
	if (nat_isdigit(c) || ((c == '-' || c == '+') && nat_isdigit(nat_char(s,len,pos+1)))) {
		return 2*' '+1;
	}
	return 2*nat_rank(c);
}

/* compare trailing - or + (none sorts first; a trailing . is compared as part of the representation) */
static int nat_cmptrail(NatToken *x, NatToken *y) {
	int tx = (x->trail == '.') ? 0 : x->trail;
	int ty = (y->trail == '.') ? 0 : y->trail;
	if (tx == ty) return 0;
	tx = tx ? nat_rank(tx) : -1;
	ty = ty ? nat_rank(ty) : -1;
	return (tx < ty) ? -1 : 1;
}

/*
	compare 2 number tokens (both full or both embedded)
	alen, blen: length of strings (for the lexical sort of unsigned 0 numbers)
	*deferred is set (if still 0) for differences that only count if there is no
	difference in the remainder of the strings (+ sign)
*/
static int nat_cmpnum(const char *a, int alen, NatToken *x, const char *b, int blen, NatToken *y, int *deferred) {
	int result, sx, sy, zx, zy, n, k, cx, cy;
	sx = x->neg ? -1 : (x->plus ? 1 : 0);
	sy = y->neg ? -1 : (y->plus ? 1 : 0);
	if (!x->full) {
		/*
			embedded number: the sign (- or + directly followed by digits) does not make
			the number negative, only groups them: a-1 < a-2 < a-10 < a1 < a10 < a+1 < a+10
			then by value, then more leading zeros first
		*/
		if (sx != sy) return (sx < sy) ? -1 : 1;
		result = nat_cmpabsint(a,x,b,y);
		if (result) return result;
		if (x->zeros != y->zeros) return (x->zeros > y->zeros) ? -1 : 1;
		return 0;
	}
	result = nat_cmpvalue(a,x,b,y);
	if (result) return result;
	if (nat_iszero(a,x) || nat_iszero(b,y)) {
		/* value 0: - < no sign < + */
		if (sx != sy) return (sx < sy) ? -1 : 1;
		if (sx == 0) {
			/*
				unsigned 0: more leading zeros first, then lexical
				(the first different character decides if it is within one of the numbers)
				e.g. 00e5d5d6 < 00f12345 < 0 < 0a12bc34 < 0e54d83c < 0e6a0000
			*/
			if (x->zeros != y->zeros) return (x->zeros > y->zeros) ? -1 : 1;
			n = x->end - x->start;
			if (y->end - y->start > n) {n = y->end - y->start;}
			for (k = 0 ; k < n ; k++) {
				cx = nat_lexrank(a,alen,x,x->start+k);
				cy = nat_lexrank(b,blen,y,y->start+k);
				if (cx != cy) return (cx < cy) ? -1 : 1;
			}
			return 0;
		}
		/* signed zeros: as other numbers (inverted for -) */
		result = nat_cmprep(a,x,b,y);
		if (result) return x->neg ? -result : result;
		if (x->zeros != y->zeros) return (x->zeros > y->zeros) ? -1 : 1;
		result = nat_cmptrail(x,y);
		return x->neg ? -result : result;
	}
	/* same (nonzero) value: compare representation (inverted for negative numbers) */
	result = nat_cmprep(a,x,b,y);
	if (result) return x->neg ? -result : result;
	/* leading zeros: more zeros first (not for numbers with a + sign: 1 < +001 < +01 < +1) */
	zx = x->plus ? 0 : x->zeros;
	zy = y->plus ? 0 : y->zeros;
	if (zx != zy) return (zx > zy) ? -1 : 1;
	/* trailing - or + (number "is longer", inverted for negative numbers) */
	result = nat_cmptrail(x,y);
	if (result) return x->neg ? -result : result;
	/* + sign only counts if the rest of the string is the same: 1 < +1 < 1a < +1a */
	if (*deferred == 0) {
		if (sx != sy) {
			*deferred = (sx < sy) ? -1 : 1;
		} else if (x->zeros != y->zeros) {
			*deferred = (x->zeros > y->zeros) ? -1 : 1;
		}
	}
	return 0;
}

/*
	compare a number token with a character token c:
	end of string, blanks (and control characters) sort before numbers,
	numbers sort before all other characters
*/
static inline int nat_cmpnumchar(int c) {
	return (c <= ' ') ? 1 : -1;
}

/* 
    "natural" sort order: deals with mixed alphabetic and numbers
    returns 0 if equal, -1 if a < b and 1 if a > b
 */
int naturalcompare(char const *a, char const *b,int alen,int blen) {
	NatToken ta,tb;
	int pos, start, sa, sb, ca = 0, cb = 0, secondary = 0, deferred = 0, result;
	if (a == NULL) {
		if (b == NULL) {
			return 0;
		} else {
			return 1;
		}
	} else if (b == NULL) {
		return -1;
	}
	/* find the first difference (not case) */
	pos = 0;
	while (1) {
		ca = nat_char(a,alen,pos);
		cb = nat_char(b,blen,pos);
		if (ca != cb) {
			if (ca == 0 || cb == 0 || nat_rank(ca) != nat_rank(cb)) break;
			/* only case differs: is only used if no other difference (last one counts) */
			secondary = (ca >= 'A' && ca <= 'Z') ? -1 : 1;
		} else if (ca == 0) {
			/* both at end */
			return secondary;
		}
		pos++;
	}
	/* move back to a position where a token starts (characters that can be part of a number) */
	start = pos;
	while (start > 0) {
		int c = UCHAR(a[start-1]);
		if (!(nat_isdigit(c) || c == '.' || c == '-' || c == '+' || c == 'e' || c == 'E')) break;
		start--;
	}
	/* compare token by token (tokens before the difference are the same) */
	sa = sb = start;
	while (1) {
		nat_gettoken(a,alen,sa,&ta);
		nat_gettoken(b,blen,sb,&tb);
		if (ta.type == NAT_END) {
			if (tb.type == NAT_END) return deferred ? deferred : secondary;
			return -1;
		} else if (tb.type == NAT_END) {
			return 1;
		}
		if (ta.type == NAT_CHAR) {
			if (tb.type == NAT_CHAR) {
				if (ta.c != tb.c) {
					result = nat_rank(ta.c) - nat_rank(tb.c);
					if (result) return (result < 0) ? -1 : 1;
				}
			} else {
				return -nat_cmpnumchar(ta.c);
			}
		} else if (tb.type == NAT_CHAR) {
			return nat_cmpnumchar(tb.c);
		} else {
			result = nat_cmpnum(a,alen,&ta,b,blen,&tb,&deferred);
			if (result) return result;
		}
		/*
			tokens are equal (but may differ in length, e.g. 1 and +1; that only happens
			for + signs, which always set deferred, so the case differences
			(secondary, only collected up to the first difference) are never needed then)
		*/
		sa = ta.end; sb = tb.end;
	}
}

int DStringCompare(DString *a, DString *b) {
	if (a == b) {return 0;}
	if (a == NULL) {
		return 1;
	} else if (b == NULL) {
		return -1;
	}
	return naturalcompare(a->string,b->string,a->size,b->size);
}

int loccompare (char const *a, char const *b,int alen,int blen) {
	if (alen >= 3) {
		if ((a[0] == 'C' || a[0] == 'c') && (a[1] == 'H' || a[1] == 'h') && (a[2] == 'R' || a[2] == 'r')) {
			a += 3; alen -= 3;
			if (alen && a[0] == '-') {
				a++; alen--;
			}
		}
	}
	if (blen >= 3) {
		if ((b[0] == 'C' || b[0] == 'c') && (b[1] == 'H' || b[1] == 'h') && (b[2] == 'R' || b[2] == 'r')) {
			b += 3; blen -= 3;
			if (blen && b[0] == '-') {
				b++; blen--;
			}
		}
	}
	return naturalcompare(a,b,alen,blen);
}

int chrmatch (char const *a, char const *b,int alen,int blen) {
	if (alen >= 3) {
		if ((a[0] == 'C' || a[0] == 'c') && (a[1] == 'H' || a[1] == 'h') && (a[2] == 'R' || a[2] == 'r')) {
			a += 3; alen -= 3;
			if (alen && a[0] == '-') {
				a++; alen--;
			}
		}
	}
	if (blen >= 3) {
		if ((b[0] == 'C' || b[0] == 'c') && (b[1] == 'H' || b[1] == 'h') && (b[2] == 'R' || b[2] == 'r')) {
			b += 3; blen -= 3;
			if (blen && b[0] == '-') {
				b++; blen--;
			}
		}
	}
	return naturalcompare(a,b,alen,blen);
}

int DStringLocCompare(DString *a, DString *b) {
	if (a == b) {return 0;}
	if (a == NULL) {
		return 1;
	} else if (b == NULL) {
		return -1;
	}
	return loccompare(a->string,b->string,a->size,b->size);
}

char *Loc_ChrString(DString *ds) {
	char *s;
	if (ds == NULL) {
		return (char *)"";
	} else {
		s = ds->string;
		if (ds->size > 3) {
			if ((s[0] == 'C' || s[0] == 'c') && (s[1] == 'H' || s[1] == 'h') && (s[2] == 'R' || s[2] == 'r')) {
				if (ds->size > 4 && s[3] == '-') {
					s += 4;
				} else {
					s += 3;
				}
			}
		}
		return s;
	}
}

void DStringAppend(DString *dstring, char *string) {
	int size = strlen(string);
	int nsize = dstring->size + size;
	DStringSetSize(dstring,nsize);
	strncpy(dstring->string+dstring->size,string,size+1);
	dstring->size = nsize;
}

void DStringAppendS(DString *dstring, char *string, int size) {
	int nsize = dstring->size + size;
	DStringSetSize(dstring,nsize);
	strncpy(dstring->string+dstring->size,string,size+1);
	dstring->string[nsize] = '\0';
	dstring->size = nsize;
}

int DStringGetLine(DString *linePtr,	FILE *f1) {
	register char *buf,*buf_end;
	int bsz;
	register char *cur;
	register int cnt;
	register int	c;
NODPRINT("prepre memsize=%ld string=%ld static=%ld",linePtr->memsize,linePtr->string,linePtr->staticspace)
	if (linePtr->memsize != -1 && linePtr->string != linePtr->staticspace) {
		buf = linePtr->string;
		buf_end = linePtr->string+linePtr->memsize;
		bsz = linePtr->memsize;
	} else {
		buf=(char *)malloc(128);
		bsz=128;
		buf_end=buf+bsz;
	}
	cur=buf;
	cnt=0;
	while ((c=getc_unlocked(f1))!=EOF) {
		if (c == '\n') break;
		*cur++=c;
		cnt++;
		if (cur == buf_end) {
			buf=(char *)realloc(buf,bsz*2);
			cur=buf+bsz;
			bsz*=2;
			buf_end=buf+bsz;
		}
	}
	if (buf_end == cur) {
		buf=(char *)realloc(buf,bsz+1);
		cur=buf+bsz;
		bsz += 1;
		buf_end=buf+bsz;
	}
	*cur='\0';
	linePtr->string = buf;
	linePtr->size = cnt;
	linePtr->memsize = bsz;
	if (c == EOF && cnt == 0) return -1;
	return cnt;
}

void SkipLine(FILE *f1) {
	register int c;
	while ((c=getc_unlocked(f1))!=EOF) {
		if (c == '\n') break;
	}
}

void InitBuffer(Buffer *buffer, int size) {
	buffer->memsize = size;
	buffer->data = (char *)malloc(size+1);
	buffer->pos = buffer->data;
	buffer->size = 0;
}

void DelBuffer(Buffer *buffer) {
	buffer->memsize = 0;
	free(buffer->data);
	buffer->data = NULL;
	buffer->pos = NULL;
	buffer->size = 0;
}

int DStringGetLine_b(DString *linePtr,	FILE *f1,Buffer *buffer) {
	char *cur = linePtr->string;
	int c,newdata=0;
	ssize_t size = 0;
NODPRINT("getline");
	while (1) {
		if (!buffer->size) {
			buffer->size = fread(buffer->data,sizeof(char),buffer->memsize,f1);
			buffer->pos = buffer->data;
NODPRINT("read buffer %d",buffer->size);
			if (!buffer->size) break;
		}
		newdata = 1;
		buffer->size--;
		c = *(buffer->pos)++;
		if  (c == '\n') {
			break;
		}
		if (linePtr->memsize <= size) {
			linePtr->size = size;
			DStringSetSize(linePtr,2*linePtr->memsize);
			cur = linePtr->string+size;
		}
		*cur++ = c;
		++size;
	}
	if (!newdata) {
		*cur = '\0';
		return -1;
	}
	linePtr->size = size;
	if (linePtr->memsize <= size) {
		DStringSetSize(linePtr,2*linePtr->memsize);
		cur = linePtr->string+size;
	}
	*cur = '\0';
	return size;
}

DStringArray *DStringArrayNew(int size) {
	DStringArray *dstringarray;
	int i;
	dstringarray = (DStringArray *)malloc(1*sizeof(DStringArray));
	dstringarray->data = (DString *)malloc(size*sizeof(DString));
	dstringarray->size = 0;
	dstringarray->memsize = size;
	dstringarray->datablock = NULL;
	for (i = 0; i < size ; i++) {
		DStringInit(dstringarray->data+i);
	}
	return dstringarray;
}

DStringArray *DStringArrayAppend(DStringArray *dstringarray,char *string,int size) {
	if (dstringarray->size == dstringarray->memsize) {
		DString *temp = NULL;
		int oldmemsize = dstringarray->memsize,i;
		dstringarray->memsize *= 2;
		/* 
			need to correct string pointer in all DStrings that point to the static space
		*/
		temp = (DString *)malloc(dstringarray->memsize*sizeof(DString));
		memcpy(temp,dstringarray->data,oldmemsize*sizeof(DString));
		for (i = 0 ; i < dstringarray->size ; i++) {
			if (dstringarray->data[i].string == dstringarray->data[i].staticspace) {
				temp[i].string = temp[i].staticspace;
			}
		}
		free(dstringarray->data);
		dstringarray->data = temp;
	}
	DStringInit(dstringarray->data+dstringarray->size);
	if (size < 0) {size = strlen(string);}
	DStringSetS(dstringarray->data+dstringarray->size, string, size);
	dstringarray->size++;
	return dstringarray;
}

DStringArray *DStringArrayFromChar(char *string,char sep) {
	DStringArray *result;
	char *cur,*prev;
	int count=1;
	cur=string;
	while(*cur) {
		if (*cur == sep) count++;
		cur++;
	}
	result = DStringArrayNew(count+1);
	cur = string;
	prev = cur;
	while(*cur) {
		if (*cur == sep) {
			DStringArrayAppend(result,prev,cur-prev);
			prev = cur+1;
		}
		cur++;
	}
	DStringArrayAppend(result,prev,cur-prev);
	return result;
}

DStringArray *DStringArrayFromCharM(char *string,char *seps) {
	DStringArray *result;
	char *cur,*prev;
	result = DStringArrayNew(5);
	cur = string;
	prev = cur;
	while(*cur) {
		if (strchr((const char *)seps,*cur)) {
			DStringArrayAppend(result,prev,cur-prev);
			do {cur++;} while(strchr((const char *)seps,*cur) && *cur);
			prev = cur;
			if (!*cur) break;
		} else {
			cur++;
		}
	}
	if (cur-prev > 0) {
		DStringArrayAppend(result,prev,cur-prev);
	}
	return result;
}

DStringArray *DStringArrayRange(DStringArray *dstringarray,int start, int end) {
	DStringArray *result;
	int i;
	result = DStringArrayNew(end-start+1);
	for (i = start; i <= end ; i++) {
		DStringCopy(result->data+(i-start), dstringarray->data+i);
	}
	result->size = end-start+1;
	return result;	
}

DStringArray *DStringArraySet(DStringArray *dstringarray,int pos,char *string,int size) {
	int i;
	if (pos >= dstringarray->memsize) {
		dstringarray->memsize = pos+1;
		dstringarray->data = (DString *)realloc(dstringarray->data,dstringarray->memsize*sizeof(DString));
		i = dstringarray->size;
		while (i <= pos) {
			DStringInit(dstringarray->data+i);
			i++;
		}
		dstringarray->size=pos+1;
	}
	if (size < 0) {size = strlen(string);}
	DStringSetS(dstringarray->data+pos, string, size);
	return dstringarray;
}

int DStringArraySearch(DStringArray *dstringarray,char *string,int size) {
	DString *astring;
	int i;
	for (i = 0; i < dstringarray->size ; i++) {
		astring = DStringArrayGet(dstringarray,i);
		if (size != -1) {
			if (astring->size == size && strncmp(astring->string,string,size) == 0) {
				return i;
			}
		} else {
			if (strcmp(astring->string,string) == 0) {
				return i;
			}
		}
	}
	return -1;
}

void DStringArrayDestroy(DStringArray *dstringarray) {
	if (dstringarray == NULL) return;
	int i=0;
	for (i =0; i < dstringarray->size ; i++) {
		if (dstringarray->data[i].string != NULL) {
			DStringClear(dstringarray->data+i);
		}
	}
	free(dstringarray->data);
	if (dstringarray->datablock) DStringDestroy(dstringarray->datablock);
	free(dstringarray);
}

void check_numfieldserror(int numfields,int numfields2,DString *line,char *filename,unsigned int *linenum) {
	if (numfields != numfields2) {
		fprintf(stderr,"ERROR in file %s",filename);
		if (linenum != NULL) {
			fprintf(stderr," at line %d",*linenum);
		}
		fprintf(stderr,": number of columns different from the header: %d instead of %d for:\n%s\n",numfields,numfields2,line->string);
		exit(1);
	}
}

int DStringGetTab(
	DString *linePtr,	FILE *f1, int maxtab, DStringArray *result, int setzero,unsigned int *numfields
) {
	register char *cur = linePtr->string;
	register int c,newdata=0;
	register unsigned int count=0,othertab=0;
	ssize_t size = 0;
NODPRINT("maxtab=%d result->memsize=%d",maxtab,result->memsize)
	maxtab += 1;
	if (maxtab > result->memsize) {
		fprintf(stderr,"cannot DStringGetTab, size of allocated DStringArray must be >= maxtab+2\n");
		exit(1);
	}
	result->data[count].string = cur;
	result->data[count].memsize = -1;
	/* fill current pos (size) in the array for now, convert to array element sizes later */
	while (1) {
		c = getc_unlocked(f1);
		if  (c == '\t') {
			if (count < maxtab) {
				result->data[count].size = size;
				/* fprintf(stdout,"count=%d size=%d\n",count, result->data[count].size); */
				count++;
			} else {
				othertab++;
			}
		} else if (c == '\n' || c == EOF) {
			if (count < maxtab) {
				result->data[count].size = size;
			}
			if (c != EOF) {newdata = 1;}
			break;
		}
		newdata = 1;
		if (linePtr->memsize <= (size+1)) {
			linePtr->size = size;
			DStringSetSize(linePtr,2*linePtr->memsize);
			cur = linePtr->string+size;
		}
		*cur++ = c;
		++size;
	}
	*cur = '\0';
	if (numfields != NULL) {
		*numfields = count+othertab+1;
	}
	if (count < maxtab) {
		count++;
		result->size = count;
	} else {
		result->size = maxtab;
	}
	/* add \0 to line*/
	linePtr->size = size;
	if (linePtr->memsize <= size) {
		DStringSetSize(linePtr,linePtr->memsize+2);
		cur = linePtr->string+size;
	}
	*cur = '\0';
	if (!newdata) {
		return -1;
	}
	/* fill rest of tab separated elements in array */
	while (count <= maxtab) {
		result->data[count++].size = size;
	}
	/* make array */
	{
	register int prevsize;
	count = 0;
	prevsize = 0;
	while (count <= maxtab) {
		int pos = result->data[count].size;
		result->data[count].size = result->data[count].size-prevsize;
		result->data[count].string = linePtr->string + prevsize;
		if (setzero) {
			result->data[count].string[result->data[count].size] = '\0';
		}
		result->data[count].memsize = -1;
NODPRINT("final count=%d size=%d %s",count, result->data[count].size,result->data[count].string)
		if (pos < linePtr->size) {prevsize = pos+1;} else {prevsize = linePtr->size;}
		count++;
	}
	}
	NODPRINT("\n==== result ====\n%d %s",size,linePtr->string);
	NODPRINT("==================== getline finished ====================");
	return 0;
}

void DStringPrintTab(FILE *f, DString *linePtr) {
	int i;
	for(i = 0 ; i < linePtr->size ; i++) {
		if (linePtr->string[i] == '\0') {fputc('\t',stderr);} else {fputc(linePtr->string[i],stderr);}
	}
}

/* 
 * Creates a Tab from a DString
 * linePtr: DString to be converted
 * maxtab: maximum number that can be converted (size of DStringArray)
 * result: resulting DStringArray
 * setzero: if 1, the tabs in the string are changed to \0, 
 *          making the array strings compatible with C strings (but changes the original string)
 * numfields: returns actual number of fields found (NULL if not needed)
 */
int DStringSplitTab(
	DString *linePtr,	int maxtab, DStringArray *result, int setzero,unsigned int *numfields
) {
	register char *cur = linePtr->string;
	register int c;
	register unsigned int count=0,othertab=0;
	ssize_t size = 0;
NODPRINT("maxtab=%d result->memsize=%d",maxtab,result->memsize)
	maxtab += 1;
	if (maxtab > result->memsize) {
		fprintf(stderr,"cannot DStringGetTab, array memsize < maxtab+1\n");
		exit(1);
	}
	result->data[count].string = cur;
	result->data[count].memsize = -1;
	/* fill current pos (size) in the array for now, convert to array element sizes later */
	while (1) {
		c = *cur;
		if  (c == '\t') {
			if (count < maxtab) {
				result->data[count].size = size;
				/* fprintf(stdout,"count=%d size=%d\n",count, result->data[count].size); */
				count++;
			} else {
				othertab++;
			}
		} else if (size >= linePtr->size) {
			if (count < maxtab) {
				result->data[count].size = size;
			}
			break;
		}
		cur++;
		++size;
	}
	if (numfields != NULL) {
		*numfields = count+othertab+1;
	}
	if (count < maxtab) {
		count++;
		result->size = count;
	} else {
		result->size = maxtab;
	}
	/* fill rest of tab separated elements in array */
	while (count <= maxtab) {
		result->data[count++].size = size;
	}
	/* make array */
	{
	register int prevsize;
	count = 0;
	prevsize = 0;
	while (count <= maxtab) {
		int pos = result->data[count].size;
		result->data[count].size = result->data[count].size-prevsize;
		result->data[count].string = linePtr->string + prevsize;
		if (setzero) {
			result->data[count].string[result->data[count].size] = '\0';
		}
		result->data[count].memsize = -1;
NODPRINT("final count=%d size=%d %s",count, result->data[count].size,result->data[count].string)
		prevsize = pos+1;
		count++;
	}
	}
	NODPRINT("\n==== result ====\n%d %s",size,linePtr->string);
	NODPRINT("==================== getline finished ====================");
	return 0;
}

int parse_pos(char *arg, int **rresult, int *rnum) {
	char *pch;
	int *result;
	int num,memsize = 5;
	result = (int *)malloc(memsize*sizeof(int));
	pch = strtok (arg, " \t,-");
	num = 0;
	while (pch != NULL) {
		if (*pch == 'x') {
			result[num++] = -1;
		} else {
			result[num++] = atoi(pch);
		}
		if (num >= memsize) {
			memsize += memsize;
			result = (int *)realloc(result, memsize*sizeof(int));
		}
		pch = strtok (NULL, " \t,-");
	}
	*rnum = num;
	*rresult = result;
	return 0;
}

int get_region(FILE *f1, DString *linePtr, int chr1pos, int start1pos, int end1pos, int max1, DString **chromosome1, int *start1, int *end1) {
	char *linepos = NULL,*scanpos = NULL,*endpos;
	ssize_t read;
	int count;
	if (chromosome1 == NULL) {
		return 1;
	}
	if (f1 == NULL) {
		DStringDestroy(*chromosome1);
		*chromosome1 = NULL;
		return 1;
	}
	while ((read = DStringGetLine(linePtr, f1)) != -1) {
NODPRINT("%s",linePtr->string)
		linepos = linePtr->string;
		scanpos = linePtr->string;
		endpos = linePtr->string+linePtr->size;
		count = 0;
		while (1) {
			if (*linepos == '\t' || *linepos == '\0' || linepos == endpos) {
				if (count == chr1pos) {
					char *pos=scanpos;
					while (*pos != '\t' && *pos != '\0' && pos != endpos) {++pos;}
					DStringSetS(*chromosome1,scanpos,pos-scanpos);
				} else if (count == start1pos) {
					sscanf(scanpos,"%d",start1);
				} else if (count == end1pos) {
					sscanf(scanpos,"%d",end1);
				}
				if (count >= max1) break;
				count++;
				scanpos = linepos+1;
			}
			if (*linepos == '\0') break;
			if (linepos == endpos) break;
			linepos++;
		}
		if (count >= max1) break;
	}
	if (read == -1) {
		DStringDestroy(*chromosome1);
		*chromosome1 = NULL;
		return 1;
	} else {
		return 0;
	}
}

/*
 * this skips the header (file position will be just after the header line),
 * and returns the header line in linePtr.
 * if numfields != NUL, it will contain the number of fields in the header
 */
void skip_header(FILE *f1, DString *linePtr, unsigned int *numfields,unsigned int *pos) {
	ssize_t read;
	unsigned int curpos=0;
	if (pos != NULL) {curpos=*pos;}
	read = DStringGetLine(linePtr, f1);
	if (read == -1) return;
	if (linePtr->size >= 16 && strncmp(linePtr->string,"##fileformat=VCF",16) == 0) {
		/* vcf style header */
		while (read != -1) {
			if (linePtr->string[0] == '\0') {
				DStringGetLine(linePtr, f1); curpos++;
				break;
			}
			if (linePtr->string[0] != '#' || linePtr->string[1] != '#') {
				break;
			}
			read = DStringGetLine(linePtr, f1); curpos++;
		}
	} else {
		while (read != -1) {
			if (linePtr->string[0] == '\0') {
				DStringGetLine(linePtr, f1); curpos++;
				break;
			}
			if (linePtr->string[0] != '#' && linePtr->string[0] != '>') break;
			read = DStringGetLine(linePtr, f1); curpos++;
		}
	}
	if (pos != NULL) {*pos = curpos;}
	if (numfields != NULL) {
		char *buffer;
		unsigned int count;
		buffer = linePtr->string;
		count = 1;
		while (*buffer != '\0') {
			if (*buffer == '\t') {count++;}
			buffer++;
		}
		*numfields = count;
	}
	NODPRINT("%s",linePtr->string)
}

FILE *fopen64_or_die(char *filename,char *mode) {
	FILE *f;
	f = fopen64(filename,mode);
	if (f == NULL) {
		fprintf(stderr,"Error opening file %s: %s.\n", filename, strerror(errno));
		exit(EXIT_FAILURE);
	}
	return(f);
}

int checksort(DString *prevchromosome1,int *prevstart1,int *prevend1,DString *prevtype1,DString *prevalt1,DString *chromosome1,int start1,int end1,DString *type1,DString *alt1,char *filename,int *nextpos,int fillprev) {
	int comp,comptype,compalt, result = 2;
 	comp = DStringLocCompare(chromosome1,prevchromosome1);
	comptype = DStringCompare(type1,prevtype1);
	compalt = DStringCompare(alt1,prevalt1);
	if (comp < 0 || (comp == 0 && 
		(start1 < *prevstart1 || (start1 == *prevstart1 && 
		(end1 < *prevend1 || (end1 == *prevend1 &&
		(comptype < 0 || (comptype == 0 && compalt < 0)
	))))))) {
		fprintf(stderr,"File (%s) is not correctly sorted (sort correctly using \"cg select -s -\")\n",filename);
		fprintf(stderr,"%s:%d-%d:%s:%s came before %s:%d-%d:%s:%s\n",prevchromosome1->string,*prevstart1,*prevend1,prevtype1->string,prevalt1->string, chromosome1->string,start1,end1,type1->string,alt1->string);
		exit(1);
	} else if (comp > 0) {
		/* prevchromosome1 = chromosome1; */
		if (fillprev) {DStringCopy(prevchromosome1,chromosome1);}
		if (nextpos) {*nextpos = 0;}
	}
	if (comp == 0 && comptype == 0 && start1 == *prevstart1 && end1 == *prevend1) {
		if (compalt == 0) {
			result = 0;
		} else {
			result = 1;
		}
	}
	if (fillprev) {
		*prevstart1 = start1; *prevend1 = end1;
		if (comptype != 0) {DStringCopy(prevtype1,type1);}
		if (compalt != 0) {DStringCopy(prevalt1,alt1);}
	}
	return result;
}

/* checksortreg(prevchromosome1,prevstart1,prevend1,chromosome1,start1,end1,argv[1]); */
int checksortreg(DString *prevchromosome,int *prevstart,int *prevend,DString *chromosome,int start,int end,char *file) {
	int comp;
	if (!prevchromosome || !chromosome) {
		return 0;
	}
 	comp = DStringLocCompare(chromosome,prevchromosome);
	if (comp < 0 || (comp == 0 && (start < *prevstart || (start == *prevstart && end < *prevend)))) {
		fprintf(stderr,"File (%s) is not correctly sorted (sort correctly using \"cg select -s -\")\n",file);
		fprintf(stderr,"%*.*s:%d-%d came before %*.*s:%d-%d\n",
			prevchromosome->size,prevchromosome->size,prevchromosome->string,
			*prevstart,*prevend,
			chromosome->size,chromosome->size,chromosome->string,
			start,end
		);
		exit(1);
	}
	*prevstart = start; *prevend = end;
	if (comp > 0) {
		DStringCopy(prevchromosome,chromosome);
		return 1;
	} else {
		return 0;
	}
}

int fileexists(const char * filename) {
	/* try to open file to read */
	FILE *file = fopen(filename, "r");
	if (file) {
		FCLOSE(file);
		return 1;
	}
	return 0;
}

char *tempfilename() {
	int fd;
	char *tmpdir,*name;
	if ((tmpdir = getenv ("TEMP")) == NULL) {
		if ((tmpdir = getenv ("TMP")) == NULL) {
			if ((tmpdir = getenv ("TMPDIR")) == NULL) {
				tmpdir = "/tmp";
			}
		}
	}
	name = malloc(strlen(tmpdir)+15);
	sprintf(name,"%s/tmpfileXXXXXX",tmpdir);
	fd = mkstemp(name);
	close(fd);
	return name;
}



#endif