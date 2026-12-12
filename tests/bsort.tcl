#!/bin/sh
# the next line restarts using wish \
exec tclsh "$0" "$@"

source tools.tcl

proc checkbsort {list} {
	set pos 1
	foreach a [lrange $list 0 end-1] {
		foreach b [lrange $list $pos end] {
			# putsvars a b
			set sorted [list $a $b]
			set sort [bsort $sorted]
			# putsvars sort
			if {$sort ne $sorted} {
				error "error on [list bsort $sorted]\n -> $sort"
			}
			set sort [bsort [list $b $a]]
			# putsvars sort
			if {$sort ne $sorted} {
				error "error2 on [list bsort [list $b $a]]\n -> $sort"
			}
		}
		incr pos
	}
	# check gnusort
	set tempfile [tempfile]
	set list [list {*}$list]
	file_write $tempfile [join [list_reverse $list] \n]\n
	set temp [split [exec gnusort8 -N $tempfile] \n]
	if {$temp ne $list} {
		error "error sorting list using gnusort8: result is\n$temp\n and should be\n$list"
	}
}

test bsort {basic} {
	bsort {chr1 chr10 chr2 chrX *}
} {chr1 chr2 chr10 chrX *}

test bsort {basic 2} {
	bsort {a1 b10 b2 a2 b1 1 *}
} {1 a1 a2 b1 b2 b10 *}

test bsort {-index 1} {
	bsort -index 1 {{1 a1} {2 b10} {3 b2} {4 a2} {5 b1} {6 1} {7 *}}
} {{6 1} {1 a1} {4 a2} {5 b1} {3 b2} {2 b10} {7 *}}

test bsort {- in string} {
	set list {-10 -2 -1 0 1e-10 1e-1 1 1.0e2 1e2 120 1.0e3 1e3 {a -2} {a -1} a-1 a-2 a-10 de-2 de-10 e-2 e-10}
	set test [bsort [list_reverse $list]]
	if {$test ne $list} {error "wrong sort"}
	checkbsort $list
} {}

test bsort {- in string} {
	set list  {-10 -2 -1 0 1e-10 1e-1 1 1.0e2 1e2 120 1.0e3 1e3 {a -10} {a -2} {a -1} a-1 a-2 a-10 de-2 de-10 e-2 e-10}
	set test [bsort [list_reverse $list]]
	if {$test ne $list} {error "wrong sort"}
	checkbsort $list
} {}


test bsort {v-chr1-1000-5000} {
	bsort {v-chr1-10000-20000 v-chr1-1000-5000}
} {v-chr1-1000-5000 v-chr1-10000-20000}

test bsort {a-1a a-10} {
	bsort {a-1a a-10}
} {a-1a a-10}

test bsort {a-1- a-10} {
	bsort {a-1- a-10}
} {a-1- a-10}

test bsort {1 +1} {
	set list {-2 -1 1 +1 2 +2 - -a + +a a}
	set test [bsort [list_reverse $list]]
	if {$test ne $list} {error "wrong sort"}
	checkbsort $list
} {}

test bsort {various combinations} {
	set list {-10 -2 -1.2 -1.10 -1.1 -1 1 +1 1.1 1.10 1.2 2 +2 10 +10 a-1 a-2 a-10 a1 a2 a10 a12 a101 a+1 a+2 a+10}
	set test [bsort [list_reverse $list]]
	if {$test ne $list} {error "wrong sort"}
	checkbsort $list
} {}

test bsort {number separated by dashes} {
	set list {a-1-1 a-1-2 a-1-10 a-2-1 a-10-1 a-10-2 a-10-10}
	set test [bsort [list_reverse $list]]
	if {$test ne $list} {error "wrong sort"}
	checkbsort $list
} {}

test bsort {number separated by dashes} {
	set list {-10 -2 -1 1 +1 2 +2 10 +10 a-1 a-2 a-10 a1 a2 a10 a12 a101 a+1 a+2 a+10}
	set test [bsort [list_reverse $list]]
	if {$test ne $list} {error "wrong sort"}
	checkbsort $list
} {}

test bsort {nums and combinations} {
	set list {-10 -2 -1 0 1e-10 1e-1 1 1.0e2 1e2 120 1.0e3 1e3 {a -2} {a -1} a-1 a-2 a-10 de-2 de-10 e-2 e-10}
	set test [bsort [list_reverse $list]]
	if {$test ne $list} {error "wrong sort"}
	checkbsort $list
} {}

test bsort {scientific notation and mixed} {
	set numbers {
		-1e4 -10e3 -1e3 -10e2 -1000 -2e2 -200 -101 -1e+2 -1e2 -10e1 -100
		-2e1 -20 -12 -1e+1 -1e1 -10 -2 -1.2 -1.10 -1.1 -1 -0.2 -1e-1
		-0.10 -0.1 -0.09 -0.011 -1e-2 -0.01 -0 0 
		10e-10 0.01 +0.01 1e-2 0.011 +0.011 0.09 0.1 +0.1 0.10 +0.10 1e-1 +1e-1 0.18 19e-2 +19e-2 0.2
		1 +1 1.1 +1.1 1.10 +1.10 1.2 1.20 2 +2
		10 +10 1e1 1e+1 12 19 20 +20 2e1 +2e1 100 +100 10e1 1e2 1e+2 +1e+2 101 200 +200
		2e2 1000 +1000 10e2 1e3 19e2 10e3 1e4 1e10 10e10 1e20 1e100
	}
	checkbsort $numbers
	set list $numbers
	foreach number $numbers {
		lappend list "a$number"
		# lappend list "a-$number"
		lappend list "${number}a"
		lappend list "${number}e"
		lappend list "${number}e+"
		lappend list "a $number"
		lappend list "a\t$number"
		lappend list "a\t$number\tb"
		lappend list "a $number b"
		lappend list "$number a"
		lappend list "$number\ta"
		lappend list "a $number"
		lappend list "a\t$number"
	}
	checkbsort [bsort $list]
} {}

test bsort {special cases of simplenum} {
	set list {
		-10-2 -10 -2 -1.2.1 -1.10.1 -1.10.2 -1.1.1 -1-2 -1a -0.2 -0.2a -0.18a -0.1.1e10 
		-0.1 0.1 0.1.1e10 0.18a 0.2 0.2a 1a 1-2 1.1.1 1.10.1 1.10.2 1.2.1 10-2 
		e-0 e-0.1 e-1 e-1.1 e-1.2 e-1.10 e-2 e-2.1 e-10 e-10.1 e0 e0.1 e1 e1.1 e1.2 e1.10 
		e1e-0 e1e-0.1 e1e-1 e1e-1.1 e1e-1.2 e1e-1.10 e1e-2 e1e-2.1 e1e-10 e1e-10.1 
		e1e0 e1e0.1 e1e1 e1e1.1 e1e1.2 e1e1.10 e1e2 e1e2.1 e1e10 e1e10.1 e2 e2.1 e10 e10.1
	}
	set test [bsort [list_reverse $list]]
	set list [list {*}$list]
	if {$test ne $list} {error "wrong sort"}
	checkbsort $list
} {}

test bsort {how to deal with combinations of simplenum, nonum and complex num} {
	set list {
		-10 -10a -2 -2a -1 -1a -0.2 -0.10 -0.1 0 0a 0.1 0.1a 0.10 0.10a 0.2 0.2a 
		1 +1 1a +1a 2 +2 2a +2a 10 +10 10a +10a 
		-a +a +a1 +a2 +a10 +a+1 +a+2 +a+10 a a-1 a-2 a-10 a1 a2 a10 a+1 a+2 a+10
	}
	set test [bsort [list_reverse $list]]
	set list [list {*}$list]
	if {$test ne $list} {error "wrong sort"}
	checkbsort $list
} {}

test bsort {all chars} {

	set list [list { } 0 1 2 3 4 5 6 7 8 9 ! \" \# $ % & \' ( ) , - . / + : \; < = > ? @ A a B b C c D d E e F f G g H h I i J j K k L l M m N n O o P p Q q R r S s T t U u V v W w X x Y y Z z \[ \\ \] ^ _ ` \{ | \} ~ *]
	set test [bsort [list_reverse $list]]
	if {$test ne $list} {error "wrong sort"}
	set olist [list { } ! \" \# $ % & \' ( ) * + , - . / 0 1 2 3 4 5 6 7 8 9 : \; < = > ? @ A B C D E F G H I J K L M N O P Q R S T U V W X Y Z \[ \\ \] ^ _ ` a b c d e f g h i j k l m n o p q r s t u v w x y z \{ | \} ~]
	set test2 [bsort $olist]
	if {$test2 ne $list} {error "wrong sort"}
	checkbsort $list

} {}

test bsort {adding to numbers} {
	# set list {-1e+1 -1e1 -10a -2a -1 -1a -1e -1e+ 1 +1 1a +1a 1a1 1a1a 1a2 1a2a 1a10 1a10a 1aa 1e 1e+ 2a +2a 10a +10a 1e1 1e+1 -a +a +a1 +a2 +a10 a a-1 a-2 a-10 a1 a2 a10 a-a aa}
	set list {-1e+1 -1e1 -10a -2a -1 -1a -1e -1e+ 1 +1 1a +1a 1a1 1a1a 1a2 1a2a 1a10 1a10a 1aa 1e 1e+ 2a +2a 10a +10a 1e1 1e+1 -a +a +a1 +a2 +a10 a a-1 a-2 a-10 a1 a2 a10 a-a aa}
	set test [bsort [list_reverse $list]]
	if {$test ne $list} {error "wrong sort"}
	checkbsort $list
} {}

test bsort {empties, blanks and *} {
	set list [list {} 1 - + a a\t\ta a\t1\ta a\t2\ta a\t10\ta a\t*\ta a1 aa a* *]
	set test [bsort [list_reverse $list]]
	if {$test ne $list} {error "wrong sort"}
	checkbsort $list
} {}

test bsort {looking for trouble} {
	set list {-1 0.1 1 +1 -a .1 /1 /2 /10 /a +a}
	set test [bsort [list_reverse $list]]
	if {$test ne $list} {error "wrong sort"}
	checkbsort $list
} {}

test bsort {bugfix: undetermined when starting with 0} {
	# 86e1 = 860, so more than (0)445
	set list {0445a746 86e1c438 903c145d 1440c004}
	set test [bsort [list_reverse $list]]
	if {$test ne $list} {error "wrong sort"}
	checkbsort $list
} {}

test bsort {bugfix: undetermined when starting with 0 + various tests} {
	foreach list {
		{-010 -001 -01 -1 -00.1 -0.1 00 0 00.1 0.1 001 01 1 +001 +01 2 0010 010 10 011 0100 0101 01000 a-0 a-01 a-1 a0 a001 a01 a1 a2 a0010 a10}
		{-001 -01 -1 -00.1 -0.1 00 0 00.1 0.1 001 01 1 +001 +01 2 0010 010 10 011 a001 a01 a1 a2 a0010 a10}
		{{ } -001 -01 -1 -0.1 00 0 0.1 001 01 1 +001 +01 +1 2 0010 010 10 011 ! !a - a001 a01 a1 a2 a0010 a10 at1ta atta}
		{-10 -2 -1 0 1e-10 1e-1 1 1.0e2 1e2 120 1.0e3 1e3 {a -2} {a -1} a-1 a-2 a-10 de-2 de-10 e-2 e-10}
		{-2 -1 1 +1 2 +2 - -a + +a a}
		{-1e4 -10e3 -1e3 -10e2 -1000 -2e2 -200 -101 -1e+2 -1e2 -10e1 -100 -2e1 -20 -12 -1e+1 -1e1 -10 -2 -1.2 -1.10 -1.1 -1 -0.2 -1e-1 -0.10 -0.1 -0.09 -0.011 -1e-2 -0.01 -0 0 10e-10 0.01 +0.01 1e-2 0.011 +0.011 0.09 0.1 +0.1 0.10 +0.10 1e-1 +1e-1 0.18 19e-2 +19e-2 0.2 1 +1 1.1 +1.1 1.10 +1.10 1.2 1.20 2 +2 10 +10 1e1 1e+1 12 19 20 +20 2e1 +2e1 100 +100 10e1 1e2 1e+2 +1e+2 101 200 +200 2e2 1000 +1000 10e2 1e3 19e2 10e3 1e4 1e10 10e10 1e20 1e100}
		{01 1 010 10}
		{0 0a 1 1a - -a}
		{-1 -1a 0 0a 1 1a -a a}
		{0 -.1 .1}
		{-10 -1e-1}
		{-2e2 -2e1}
		{a+0.01 a+0.10}
		{a01 a10}
		{01 1 02 010}
	} {
		checkbsort $list
		set test [bsort [list_reverse $list]]
		if {$test ne $list} {error "wrong sort for: $list"}
	}
} {}

test bsort {bugfix: a00f a0e} {
	set list {a00 a00f a0e}
	set list {00f 0e 1e-1 01e 01f 1e a00 a00f a0e}
	checkbsort $list
} {}

test bsort {-chromosome} {
	bsort -sortchromosome {chr1 chr10 chr2 chrX 2 1 11 3 *}
} {chr1 1 chr2 2 3 chr10 11 chrX *}

test bsort {bugfix random sort} {
	set result {}
	lappend result [bsort {00e5d5d6-7635-484b-8b93-0c9292631202 0e54d83c-e491-4c14-bc53-783bb0bd9d1c}]
	lappend result [bsort {0e54d83c-e491-4c14-bc53-783bb0bd9d1c 00e5d5d6-7635-484b-8b93-0c9292631202}]
} {{00e5d5d6-7635-484b-8b93-0c9292631202 0e54d83c-e491-4c14-bc53-783bb0bd9d1c} {00e5d5d6-7635-484b-8b93-0c9292631202 0e54d83c-e491-4c14-bc53-783bb0bd9d1c}}

test bsort {bugfix random sort2} {
	set result {}
	lappend result [bsort {01e0e5f9-3a44-4338-98c6-6bd63ade1c8e 1e00acc8-6cb7-41b5-b554-4f7f3048f361}]
	lappend result [bsort {1e00acc8-6cb7-41b5-b554-4f7f3048f361 01e0e5f9-3a44-4338-98c6-6bd63ade1c8e}]
} {{01e0e5f9-3a44-4338-98c6-6bd63ade1c8e 1e00acc8-6cb7-41b5-b554-4f7f3048f361} {01e0e5f9-3a44-4338-98c6-6bd63ade1c8e 1e00acc8-6cb7-41b5-b554-4f7f3048f361}}

test bsort {bugfix: hex ids with e and leading zeros (consistent order)} {
	# was cyclic: 01f00000 < 1a00acc8 < 01e0e5f9 < 01f00000 and 00f12345 < 0a12bc34 < 00e5d5d6 < 00f12345
	set list {00e5d5d6 00f12345 0 0a12bc34 0e54d83c 01f00000 1a00acc8 01e0e5f9 1e00acc8 0994940e}
	set test [bsort [list_reverse $list]]
	if {$test ne $list} {error "wrong sort: $test"}
	checkbsort $list
} {}

test bsort {bugfix: sign not followed by number vs leading zeros} {
	# + +a ... vs +00 gave the same result in both directions
	set list {+00 +01 +1 + +a +e a}
	set test [bsort [list_reverse $list]]
	if {$test ne $list} {error "wrong sort: $test"}
	checkbsort $list
} {}

test bsort {bugfix: embedded number with leading zeros vs embedded +} {
	# a0010 sorted before a+1 (while a10 sorts after a+1)
	set list {a001 a01 a1 a10 a+0.01 a+1}
	set test [bsort [list_reverse $list]]
	if {$test ne $list} {error "wrong sort: $test"}
	checkbsort $list
} {}

test bsort {bugfix: leading zeros and numbers followed by . or -} {
	# 0- vs 00. gave the same result in both directions
	# (unsigned zeros: more leading zeros first, then lexical)
	set list {00 00. 0 0- 01 01- 1 1- 1.}
	set test [bsort [list_reverse $list]]
	if {$test ne $list} {error "wrong sort: $test"}
	checkbsort $list
} {}

# -------------------------------------------------------------------------
# tests covering the different rules/code paths of the (rewritten) naturalcompare
# -------------------------------------------------------------------------

proc checksortlist {list} {
	# list must be in the correct sort order: check sort of reversed and shuffled list + pairwise
	set list [list {*}$list]
	set test [bsort [list_reverse $list]]
	if {$test ne $list} {error "wrong sort of reversed list:\n$test\nshould be\n$list"}
	set temp $list
	set shuffled {}
	expr {srand(1)}
	while {[llength $temp]} {
		set i [expr {int(rand()*[llength $temp])}]
		lappend shuffled [lindex $temp $i]
		set temp [lreplace $temp $i $i]
	}
	set test [bsort $shuffled]
	if {$test ne $list} {error "wrong sort of shuffled list:\n$test\nshould be\n$list"}
	checkbsort $list
}

test bsort {naturalcompare: equal values, different representation} {
	# value, then representation: integer < decimal < scientific notation (then by character),
	# then leading zeros (more first), + only if everything else is equal, case last
	checksortlist {001 01 1 +01 +1 01.0 1.0 +1.0 1.00 0.1e1 1.0e0 10e-1 1e-0 01e0 1E0 1e0 +1e0 1e00 1e+0}
} {}

test bsort {naturalcompare: equal negative values (representation inverted, zeros not)} {
	checksortlist {-1e+0 -1e00 -01e0 -1e0 -10e-1 -1.00 -1.0 -001 -01 -1}
} {}

test bsort {naturalcompare: long integers and decimals are compared exactly} {
	checksortlist {9007199254740992 9007199254740993 1234567890123456789 12345678901234567890 12345678901234567891 99999999999999999999 100000000000000000000}
	checksortlist {0.09999999999999999999 0.1 0.10000000000000000001 0.10000000000000000002}
	checksortlist {-100000000000000000000 -99999999999999999999 -12345678901234567891 -12345678901234567890 -0.1 -0.09999999999999999999}
} {}

test bsort {naturalcompare: scientific notation beyond the double range (as double: inf, 0)} {
	checksortlist {-1e400 -1e-400 0 1e-400 1e-300 1e308 1e400 2e400}
} {}

test bsort {naturalcompare: leading zeros before rest of string, + after} {
	checksortlist {001 01b 1 +001 +01 +1 1a +1a 1b 2}
} {}

test bsort {naturalcompare: trailing . - + after number} {
	# trailing . is part of the number (1 < 1.), before leading zeros; - and + after leading zeros
	checksortlist {-10.5 -10.txt -10-2 -10 01-2 1 1a 1-2 1+2 001.txt 1. 1.txt 1.5 10}
} {}

test bsort {naturalcompare: embedded numbers} {
	# embedded: integers only; - or + before digits only groups
	checksortlist {a a-1 a-2 a-10 a001 a01 a1 a2 a010 a10 a+1 a+10 a! a-a a.1 aa}
	checksortlist {v1.2 v1.2-rc1 v1.2a v1.9 v1.10 v1.10.1 v1.10.2 v2 v2.0 v10}
	checksortlist {file01.txt file1.txt file1.txt.gz file1a.txt file2.txt file10.txt file.txt}
} {}

test bsort {naturalcompare: full numbers only at start or after blank} {
	checksortlist {-2 -1 {a -2} {a -1} {a 1} {a 1.10} {a 1.5} a-1 a-2 a1.5 a1.10}
	checksortlist [list chr1\t20 chr1\t100 chr1:20-30 chr1:100-200 chr1_gl000192_random chr2\t1 chr10\t5 chrX\t1]
} {}

test bsort {naturalcompare: end, blanks and control characters before numbers} {
	checksortlist [list a a\x01 a\t a\t1 {a } {a -1} {a 1} a1 a! aa a*]
} {}

test bsort {naturalcompare: case only if no other difference (last case difference counts)} {
	checksortlist {a01 A1 a1 AA aA Aa aa aB Ab B b}
} {}

test bsort {naturalcompare: hexadecimal ids (0 and e notation)} {
	# unsigned zero (incl. 0e54d83c and underflow 0994940e-8245): more leading zeros first, then lexical
	# large exponents (340e8462): compared as double (inf)
	checksortlist {00e5d5d6 00f12345 0994940e-8245 0 0a12bc34 0a57af35 0e54d83c 0e5d0000 0e6a0000 0f000000 1a00acc8 01e0e5f9 1e00acc8 340e8462 4e4580d1}
} {}

test bsort {naturalcompare: non-ascii characters sort after ascii (by utf-8 bytes)} {
	checksortlist [list a e1 z * Ã© Ã©1 Ã©2 Ã©10 Ã¼ æ¥æ¬]
} {}

test bsort {naturalcompare: consistency over mixed set} {
	# all pairs in both orders must agree with one sort order (no cycles)
	set list {
		-1e400 -10-2 -10 -2 -1.10 -1.1 -1-2 -1 -1a -0.1 -.1 0 00 0.0 0.0.1 0- 00e5 0e5 0e54d 0e5d 0a 0f
		01 01-2 1 +1 001.txt 1. 1.0 1e0 1e00 1a +1a 1-2 1+2 1.5 2 10 1e1 1e+1 +10 12345678901234567890
		a a-1 a-10 a1 a01 a10 a+1 a! a-a aa {a -1} {a 1} {a 1.5} A1 Aa aA
		v1.2 v1.10 v1.10.1 340e8462 4e4580d1 0994940e-8245 + - . e E +a -a .1 *
	}
	checkbsort [bsort $list]
} {}


if 0 {

	COPT="-g make ../bin/test_naturalcompare

	COPT="-g -DDEBUG=1" make ../bin/test_naturalcompare
	COPT="-g -DDEBUG=1" make ../bin/testfile_naturalcompare
	gcc -g check_naturalcompare.c tools.c
	../bin/test_naturalcompare 00 00f 0 0e 0.1 1e-1 01e 01f 1e a00 a00f a0e 2> /dev/null | grep ' > '

	../bin/test_naturalcompare 1e-1 01e


	../bin/test_naturalcompare 0e 0f
	../bin/test_naturalcompare 01e 01f
	../bin/test_naturalcompare 01f 1e
	../bin/test_naturalcompare a01e a01f
	../bin/test_naturalcompare a1e a01f 
	../bin/test_naturalcompare a00f a0e
	../bin/test_naturalcompare 00f 0e
	../bin/test_naturalcompare 01f 1e-1
	../bin/test_naturalcompare 01f 01e
	../bin/test_naturalcompare a00f a0a
	../bin/test_naturalcompare 00     01 # on 0
	../bin/test_naturalcompare -010 -001 -01 -1 -00.1 -0.1 00 0 00.1 0.1 +001 001 +01 01 1 2 0010 010 10 011 0100 0101 01000 a-0 a-01 a-1 a0 a001 a01 a1 a2 a0010 a10 2> /dev/null | grep ' > '
	../bin/test_naturalcompare ' ' -001 -01 -1 -0.1 00 0 0.1 001 +001 01 +01 1 2 0010 010 10 011 '!' '!a' - a001 a01 a1 a2 a0010 a10 at1ta atta 2> /dev/null | grep ' > '
	../bin/test_naturalcompare -10 -2 -1 0 1e-10 1e-1 1 1.0e2 1e2 120 1.0e3 1e3 'a -2' 'a -1' a-1 a-2 a-10 de-2 de-10 e-2 e-10 2> /dev/null | grep ' > '
	../bin/test_naturalcompare -2 -1 1 +1 2 +2 - -a + +a a  2> /dev/null | grep ' > '
	../bin/test_naturalcompare -1e4 -10e3 -1e3 -10e2 -1000 -2e2 -200 -101 -1e+2 -1e2 -10e1 -100 -2e1 -20 -12 -1e+1 -1e1 -10 -2 -1.2 -1.10 -1.1 -1 -0.2 -1e-1 -0.10 -0.1 -0.09 -0.011 -1e-2 -0.01 -0 0 10e-10 0.01 +0.01 1e-2 0.011 +0.011 0.09 0.1 +0.1 0.10 +0.10 1e-1 +1e-1 0.18 19e-2 +19e-2 0.2 1 +1 1.1 +1.1 1.10 +1.10 1.2 1.20 2 +2 10 +10 1e1 1e+1 12 19 20 +20 2e1 +2e1 100 +100 10e1 1e2 1e+2 +1e+2 101 200 +200 2e2 1000 +1000 10e2 1e3 19e2 10e3 1e4 1e10 10e10 1e20 1e100 2> /dev/null | grep ' > '
# 	../bin/test_naturalcompare -1e+1 -1e1 -10a -2a -1 -1a -1e -1e+ 1 +1 1a +1a 1a1 1a1a 1a2 1a2a 1a10 1a10a 1aa 1e 1e+ 2a +2a 10a +10a 1e1 1e+1 -a +a +a1 +a2 +a10 a a-1 a-2 a-10 a1 a2 a10 a-a aa 2> /dev/null | grep ' > '

	../bin/test_naturalcompare 01 1 010 10
	../bin/test_naturalcompare - -a 0 1 0a 1a
	../bin/test_naturalcompare -1 -1a -a 0 0a 1 1a a | less
	../bin/test_naturalcompare  -.1 0 .1

	../bin/test_naturalcompare -10 -1e-1
	../bin/test_naturalcompare -2e2 -2e1

	../bin/test_naturalcompare 0e54d83c-e491-4c14-bc53-783bb0bd9d1c 00e5d5d6-7635-484b-8b93-0c9292631202
	../bin/test_naturalcompare 00e5d5d6-7635-484b-8b93-0c9292631202 0e54d83c-e491-4c14-bc53-783bb0bd9d1c

	../bin/test_naturalcompare 00e5d 0e54d
	../bin/test_naturalcompare 0e54d 00e5d

	../bin/test_naturalcompare 01e0e5f9-3a44-4338-98c6-6bd63ade1c8e 1e00acc8-6cb7-41b5-b554-4f7f3048f361
	../bin/test_naturalcompare 1e00acc8-6cb7-41b5-b554-4f7f3048f361 01e0e5f9-3a44-4338-98c6-6bd63ade1c8e

	../bin/test_naturalcompare 01e0e5f9 1e00acc8
	../bin/test_naturalcompare 1e00acc8 01e0e5f9

	../bin/test_naturalcompare 01a0e5f9 1a00acc8
	../bin/test_naturalcompare 1a00acc8 01a0e5f9

	cg select -overwrite 1 -f PL-gatk-rdsbwa-NA19238chr2122 ../tests/data/annot_compar-exomes_yri_parts.tsv /tmp/temp
	../bin/testfile_naturalcompare /tmp/temp
}

testsummarize
