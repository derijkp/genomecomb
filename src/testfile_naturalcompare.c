/*
 * testfile_naturalcompare: consistency check of naturalcompare on a set of strings
 * usage: testfile_naturalcompare file ?maxexamples?
 * file contains one string per line; reports
 *  - asymmetric pairs (cmp(a,b) != -cmp(b,a)), e.g. result depends on argument order
 *  - order violations: after sorting, pairs that are not in order (non-transitivity),
 *    with an intermediate c where possible (a < c < b but a > b)
 * build: gcc -O2 check_naturalcompare.c tools.c -o check_naturalcompare
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "tools.h"

static int cmp(const char *a,const char *b) {
	int c = naturalcompare(a,b,strlen(a),strlen(b));
	return (c<0)?-1:(c>0)?1:0;
}
static int qcmp(const void *x,const void *y) {return cmp(*(char **)x,*(char **)y);}

int main(int argc, char *argv[]) {
	FILE *f; char *line = NULL; size_t lsize = 0; ssize_t read;
	char **s = NULL; int n = 0, memsize = 0, i, j, k, maxex = 20;
	long asym = 0, order = 0;
	if (argc < 2) {fprintf(stderr,"Format is: check_naturalcompare file ?maxexamples?\n"); exit(EXIT_FAILURE);}
	if (argc > 2) maxex = atoi(argv[2]);
	f = fopen(argv[1],"r");
	if (f == NULL) {fprintf(stderr,"could not open %s\n",argv[1]); exit(EXIT_FAILURE);}
	while ((read = getline(&line,&lsize,f)) != -1) {
		if (read && line[read-1] == '\n') line[--read] = '\0';
		if (n == memsize) {memsize = memsize ? 2*memsize : 1024; s = realloc(s,memsize*sizeof(char *));}
		s[n++] = strdup(line);
	}
	fclose(f);
	for (i = 0 ; i < n ; i++) {
		if (cmp(s[i],s[i]) != 0) {printf("not equal to itself: '%s'\n",s[i]);}
		for (j = i+1 ; j < n ; j++) {
			int c1 = cmp(s[i],s[j]), c2 = cmp(s[j],s[i]);
			if (c1 != -c2) {
				if (asym++ < maxex) printf("asymmetric: '%s' <> '%s' = %d, reverse = %d\n",s[i],s[j],c1,c2);
			}
		}
	}
	qsort(s,n,sizeof(char *),qcmp);
	for (i = 0 ; i < n ; i++) {
		for (j = i+1 ; j < n ; j++) {
			if (cmp(s[i],s[j]) > 0) {
				if (order++ < maxex) {
					printf("order violation: '%s' > '%s'",s[i],s[j]);
					for (k = 0 ; k < n ; k++) {
						if (cmp(s[i],s[k]) < 0 && cmp(s[k],s[j]) < 0) {printf(" but '%s' < '%s' < '%s'",s[i],s[k],s[j]); break;}
					}
					printf("\n");
				}
			}
		}
	}
	printf("strings: %d asymmetric pairs: %ld order violations: %ld\n",n,asym,order);
	exit((asym || order) ? 1 : 0);
}