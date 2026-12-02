/*
 *    GMP RANDOM GENERATION WITH SODIUM LIBRARY
 *             ahmet.tekelioglu@gmail.com
 *
 *             Documents
 *             ===================
 *             https://gmplib.org/#DOWNLOAD
 *             https://home.cs.colorado.edu/~srirams/courses/csci2824-spr14/gmpTutorial.html
 *             http://web.mit.edu/gnu/doc/html/gmp_1.html
 *             $ tar xf gmp-6.2.1.tar.xz
 *             $ sudo apt-get install m4
 *             $ ./configure
 *             $ make && make check
 *             $ sudo make install
 *
 *             https://doc.libsodium.org/installation
 *                 ./configure
 *                 make && make check
 *                 sudo make install
 *
 *             https://www.omnicalculator.com/math/remainder
 *             https://www.mathematical.com/primes0to1000k.html
 *             http://compoasso.free.fr/primelistweb/page/prime/liste_online_en.php
 *
 *             Files
 *             =============
 *             gmprandom.c
 *
 *             Compile & Run
 *             =============
 *             gcc rabin-miller.c -o rm -lsodium -lgmp -lm
 *
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <sodium.h>
#include <gmp.h>

#define RANDOMNUMSIZE  9
#define PRIMESCEILING  10000    // SEARCH FOR SMALL PRIMES UP TO 10,000
#define PRIMELISTSIZE  1229     // ALOOCATE ENOUGH SPACE TO SAVE SMALL PRIMES
#define RABINMILLERLIM 128

#define TESTRANDOM 579079      // 579079
#define TESTBASE   99908

void randomSodium(char *, int);
void zeroPadding(char *, int);
int  smallPrimes(int *, int);
char isPrime(mpz_t, int, int *);
char rabinMiller(mpz_t);
int isPrimitiveElement(mpz_t, mpz_t, int);

// GLOBAL VARIABLES
int primes[PRIMELISTSIZE];


int main () {
    /*
    printf("UINT_MAX= %010u\n", UINT_MAX);
    printf("INT_MAX= %010d\n", INT_MAX);
    printf("LONG_MAX= %010ld\n", LONG_MAX);
    */

    gmp_randstate_t randstate;
    gmp_randinit_default(randstate);

    mpz_t randP, randQ, alpha, pMinus2, g, pMinus1;
    mpz_inits(randP, randQ, alpha, pMinus2, g, pMinus1, (mpz_ptr) 0);

    // INITIALISE THE SMALL PRIMES
    int nPrimes = smallPrimes(primes, PRIMESCEILING);
    int i;

    char type = '?';
    while(type != 'P') {
        // INITIALISE LONG RANDOM VARIABLE
        if(sodium_init()<0) return -1;
        char strRandom[RANDOMNUMSIZE+1];
        randomSodium(strRandom, RANDOMNUMSIZE);

        int rc = mpz_set_str(randP, strRandom, 10);

        // mpz_set_ui(rand, TESTRANDOM); // ********* DELETE AND USE RANDOM *********
        // gmp_printf("rand= %Zd", rand);
        // rc = rabinMiller(rand);
        // exit(EXIT_SUCCESS);

        type = isPrime (randP, nPrimes, primes);
        if(type == 'P') {
            mpz_sub_ui(randQ, randP, 1);
            mpz_tdiv_q_ui(randQ, randQ, 2);

            type = isPrime (randQ, nPrimes, primes);
            if(type == 'P') {
                mpz_sub_ui(pMinus2, randP, 2);
                // seed is timestamp
                gmp_randseed_ui(randstate, (unsigned long)time(NULL));
                i = 0;
                do {
                    do {
                        mpz_urandomm(alpha, randstate, pMinus2);
                    } while(mpz_cmp_ui(alpha, 3) < 0);
                    mpz_sub_ui(pMinus1, randP, 1);
                    mpz_powm_ui(g, alpha, 2, randP);
                    i++;
                } while (mpz_cmp_ui(g, 1) == 0 || mpz_cmp(g, pMinus1) == 0);
            }
        }
    }

    gmp_printf("random prime P = %Zd\n", randP);
    gmp_printf("random prime Q = %Zd\n", randQ);
    gmp_printf("g = %Zd\n", g);
    printf("i= %d\n", i);

    int rc = isPrimitiveElement(randP, g, 0);
    if (rc == 0)
        printf("PRIMITIVE ELEMENT FOUND!\n");

    mpz_clears(randP, randQ, alpha, pMinus2, g, pMinus1, (mpz_ptr) 0);
    exit(EXIT_SUCCESS);
}

int isPrimitiveElement(mpz_t p, mpz_t g, int vOpt) {
    mpz_t gPow;
    mpz_inits(gPow, (mpz_ptr) 0);

    printf("Verifying...\n");
    int cnt=0;
    for(int i = 0; mpz_cmp_ui(p, i) != 0; i++) {
        mpz_powm_ui(gPow, g, i, p);
        if(i > 0 && mpz_cmp_ui(gPow, 1) == 0) break;
        if(vOpt==1) gmp_printf("gPow = %Zd\n", gPow);
        cnt++;
    }

    // printf("cnt= %d\n", cnt);
    printf("ORDER of G = %d\n", cnt);
    mpz_sub_ui(gPow, p, 1);
    int rc = mpz_cmp_ui(gPow, cnt);
    if(rc != 0) rc = cnt;
    mpz_clears(gPow, (mpz_ptr) 0);
    return rc;
}

char rabinMiller(mpz_t rand) {
    // C ==> COMPOSITE, P ==> PROBABLY PRIME
    // At this point evens are already filtered out by isPrime()
    if(mpz_even_p(rand))
        return 0;    // not acceptable
    if((mpz_cmp_ui(rand, 3)) < 0) {
        return 0;    // not acceptable
    }

    mpz_t remainder, s, sNext;
    mpz_inits (remainder, s, sNext, (mpz_ptr) 0);
    mpz_sub_ui(s, rand, 1);

    // STEP 1
    int t = 0;
    do {
        mpz_clear(remainder);
        mpz_init(remainder);
        mpz_tdiv_qr_ui (sNext, remainder, s, 2);
        if((mpz_cmp_ui(remainder, 0)) == 0) {
            mpz_set(s, sNext);
            t++;
        } else {
            break;
        }
    } while (1);

    mpz_clears(remainder, sNext, (mpz_ptr) 0);
    // gmp_printf("s= %Zd\n", s);
    // printf("t= %d\n", t);

    // STEP 2
    gmp_randstate_t randstate;
    gmp_randinit_default(randstate);
    gmp_randseed_ui(randstate, (unsigned long)time(NULL)); // seed is timestamp

    mpz_t base, v, diff;
    mpz_inits(base, v, diff, (mpz_ptr) 0);

    int isComposite = '?';
    for(int k = 0; isComposite != 'C' && k < RABINMILLERLIM; k++) {
        mpz_urandomm(base, randstate, rand);
        // mpz_print("base= ", base);
        // mpz_set_ui(base, TESTBASE);   // ******* TEMPORARILY TESTBASE *******

        int i;
        for(i = 0; isComposite == '?' && i < t; i++) {
            mpz_powm(v, base, s, rand);
            // printf ("===> %d, ", i);
            // gmp_printf("*** v= %Zd\n", v);
            mpz_sub(diff, v, rand);
            if(mpz_cmp_si(diff, -1) == 0) {
                isComposite = 'P';        // v == -1 (mod n)
            } else if(i == 0 && mpz_cmp_ui(v, 1) == 0) {
                isComposite = 'P';        // v == 1 first time
            } else if(i > 0 && mpz_cmp_ui(v, 1) == 0) {
                isComposite = 'C';
            }
            mpz_mul_ui(s, s, 2);
            mpz_mod(s, s, rand);
        }

        if(isComposite != 'P' && i == t && mpz_cmp_si(diff, -1) != 0) {
            isComposite = 'C';        // max iterations
        }
    }

    mpz_clears(s, base, v, diff, (mpz_ptr) 0);

    return isComposite;
}

char isPrime(mpz_t rand, int nPrimes, int *primes) {
    // C ==> COMPOSITE, P ==> PROBABLY PRIME
    mpz_t divisor, remainder;
    mpz_inits(divisor, remainder, (mpz_ptr) 0);

    char isPrime = '?';
    for(int i=0; i<nPrimes; i++) {
        mpz_set_ui(divisor, primes[i]);
        mpz_tdiv_r(remainder, rand, divisor);
        if(mpz_cmp_ui(remainder, 0) == 0) {
            // printf("divisible by %d\n", primes[i]);
            isPrime = 'C';
            break;
        }
    }
    mpz_clears(divisor, remainder, (mpz_ptr) 0);
    if (isPrime == 'C')
        return (isPrime);
    else
        return rabinMiller(rand);
}

void randomSodium(char *buffer, int size) {
    // Generates a random number RANDOMNUMSIZE digits long by concatentating
    // 9-digit-long random numbers and finally adding a smaller number if
    // necessary.
    uint32_t rand;
    int i, index;
    char temp[18]; // 8 digits padding + 9 digits random int + NULL terminator
    char bits[9];

    int iterations = size / 9;
    int remainder  = size % 9;
    // printf ("iterations=%d, remainder=%d\n", iterations, remainder);

    // 1- iterations
    for(i=0; i<iterations; i++) {
        // random number is 0 ... 999,999,999
        rand = randombytes_uniform(1000000000);
        zeroPadding(bits, rand);
        index = 9*i;
        memcpy(buffer+index, bits, 9);
    }

    // 2- remainder
    // random number is 0 ... 999,999,999
    rand = randombytes_uniform(1000000000);
    zeroPadding(bits, rand);
    index = 9*i;
    memcpy(buffer+9*i, bits, remainder);
    buffer[index+remainder] = 0;

    randombytes_close();
}

void zeroPadding (char * str, int n) {
    // converts integer n to string str with zero padding to the left
    char temp[18]; // 8 noughts + 9 digits + null terminator = 18
    // printf("%d\n", n);
    sprintf(temp, "00000000%d", n);
    int ix  = strlen(temp) - 9;
    memcpy(str, temp+ix, 9);
}

int smallPrimes (int *primes, int n) {
    int i, j;
    int nPrimes = 0;
    // initialise a temp array to hold n boolean values, set all to 1 (prime)
    char *temp = (char *) malloc(n * sizeof(char));
    for (i = 2; i < n; i++) temp[i] = 1;

   // loop to identify the ones which are not primes
    i = 2;
    while ( pow(i,2) < n ) {
        // Ferguson, Schneier, Kohno Section 10.2, pp 166
        j = 2;
        while(i*j <= n) {
            temp [i*j] = 0;
            j++;
        }
        while (temp[++i] == 0);
    }

    // determine the number of primes in this range
    for (i = 2; i < n; i++)
        if(temp[i] == 1)
            nPrimes++;

    // copy the primes to an integer array
    j = 0;
    for (i = 2; i < n; i++)
        if(temp[i] == 1) {
            primes[j++] = i;
        }

    free(temp);
    // printf ("#define PRIMELISTSIZE %d\n", nPrimes);  // PRIMELISTSIZE
    return(nPrimes);
}
