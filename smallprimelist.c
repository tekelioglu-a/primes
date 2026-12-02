/**
 *    The Sieve of Eratosthenes
 *             ahmet.tekelioglu@gmail.com
 *
 *             Documents
 *             ===================
 *
 *             Files
 *             =============
 *             sieve.c
 *
 *             Compile
 *             =============
 *             gcc smallprimelist.c -o sieve -lm
 *
 */

#include <stdio.h>
#include <stdlib.h>
#include <getopt.h>
#include <math.h>

#define N 2000

int main(int argc, char *argv[]) {
    /**
     *    GETOPTS()
     */
    int opt = 0;
    long n = N;
    static struct option long_options[] = {
                {"n",      required_argument, 0, 'n' },
                {0,        0,                 0, 0   }
    };

    int long_index = 0;
    while ((opt = getopt_long(argc, argv,"n:",
                                long_options, &long_index )) != -1) {
        switch (opt) {
            case 'n' :
                n = atoi(optarg);
                break;
            default:
                // print_usage();
                exit(EXIT_FAILURE);
        }
    }

    if (n<2 || n > pow(2, 20)) {
        printf ("Please choose a different n between 2 and 2^20.\n");
        exit(EXIT_FAILURE);
    }

    printf("Searching to %li\n", n);

    /**
     *    INITIALISE THE PRIME ARRAY
     */

    int i, j;
    char *temp = (char *) malloc(n * sizeof(char));
    for (i = 2; i < n; i++) temp[i] = 1;

    /**
     *    LOOP TO IDENTIFY THE PRIME NUMBERS
     */

    i = 2;
    while ( pow(i,2) < n ) {
        // We have found a prime i. Mark all multiples off i composite.
        /*
        for (j = 2*i; j <= n; j = j+i)
            temp[j] = 0;
        */
        printf("i=%d\n", i);
        j = 2;
        while(i*j <= n) {
            printf("%d, ", i*j);
            temp [i*j] = 0;
            j++;
        }
        printf("-- \n");


         // Look for the next prime in our list.
         // It can be shown that this loop never results in the condition i>n,
         // which would access a nonexistant b sub i.

        printf("i=%d\n", i);
        while (temp[++i] == 0) {
            printf ("temp[%d]=%d ... ", i, temp[i]);
        };
        printf ("next: %d\n", i);
    }

    // determine the number of primes in this range
    int nPrimes = 0;
    for (i = 2; i < n; i++)
        if(temp[i] == 1)
            nPrimes++;
    printf("nPrimes= %d\n", nPrimes);


    /**
     *    PRINT OUT THE LIST OF PRIMES
     */

    printf("RESULTS\n");
    for (i = 2; i < n; i++) {
        if(temp[i] == 1)
            printf("%i, ", i);
    }
    printf("\n");
    printf("nPrimes= %d\n", nPrimes);

    char *primes = (char *) malloc(nPrimes * sizeof(char));
    j = 0;
    for (i = 2; i < n; i++)
        if(temp[i] == 1) {
            primes[j++] = i;
        }

    printf("PRIMES ARRAY:\n");
    for(i=0; i<nPrimes; i++)
        printf("%d, ", primes[i]);

    printf("\n");

    free(temp);
    free(primes);
    exit(EXIT_SUCCESS);
}
