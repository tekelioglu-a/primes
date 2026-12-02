/**
 *    The Sieve of Eratosthenes
 *             ahmet.tekelioglu@gmail.com
 *
 *    Compile: gcc -std=c11 -O2 -Wall -Wextra smallprimelist.c -o sieve
 *    Usage:   ./sieve [-n upper_limit] [-h]
 *
 *    The upper limit is exclusive: primes satisfy 2 <= p < n.
 */

#include <stdio.h>
#include <stdlib.h>
#include <getopt.h>
#include <errno.h>

#define N 2000
#define MAX_N (1L << 20)

static void print_usage(FILE *stream, const char *program)
{
    fprintf(stream,
            "Usage: %s [-n upper_limit] [-h]\n"
            "Generate prime numbers using the Sieve of Eratosthenes.\n\n"
            "Options:\n"
            "  -n, --n LIMIT    Exclusive upper limit (2 to %ld; default: %d).\n"
            "  -h, --help       Display this help and exit.\n\n"
            "Example: %s -n 10000\n",
            program, MAX_N, N, program);
}

int main(int argc, char *argv[])
{
    int opt;
    long limit = N;
    static const struct option long_options[] = {
        {"n", required_argument, 0, 'n'},
        {"help", no_argument, 0, 'h'},
        {0, 0, 0, 0}
    };

    /* Parse and validate the command-line options. */
    while ((opt = getopt_long(argc, argv, "hn:", long_options, NULL)) != -1) {
        switch (opt) {
        case 'h':
            print_usage(stdout, argv[0]);
            return EXIT_SUCCESS;
        case 'n': {
            char *end;
            errno = 0;
            limit = strtol(optarg, &end, 10);
            if (errno == ERANGE || end == optarg || *end != '\0' ||
                limit < 2 || limit > MAX_N) {
                fprintf(stderr, "Please choose an integer n between 2 and %ld.\n",
                        MAX_N);
                return EXIT_FAILURE;
            }
            break;
        }
        default:
            print_usage(stderr, argv[0]);
            return EXIT_FAILURE;
        }
    }

    if (optind != argc) {
        print_usage(stderr, argv[0]);
        return EXIT_FAILURE;
    }

    /* The validated limit fits in int on the intended Linux platform. */
    const int n = (int)limit;
    printf("Searching to %d\n", n);

    /* Allocate one byte per candidate; indices run from 0 to n-1. */
    unsigned char *temp = malloc((size_t)n * sizeof *temp);
    if (temp == NULL) {
        perror("malloc");
        return EXIT_FAILURE;
    }

    temp[0] = 0;
    temp[1] = 0;
    for (int i = 2; i < n; ++i)
        temp[i] = 1;

    /* Sieve of Eratosthenes. Only primes need to mark their multiples.
     * Start at i*i: smaller multiples were marked by smaller primes.
     * The division-based outer bound avoids overflow in the test.
     * With MAX_N = 2^20, the inner index arithmetic also fits in int.
     */
    for (int i = 2; i <= (n - 1) / i; ++i) {
        if (temp[i] == 0)
            continue;

        for (int j = i * i; j < n; j += i)
            temp[j] = 0;
    }

    /* Count the primes before allocating their integer array. */
    int nPrimes = 0;
    for (int i = 2; i < n; ++i)
        if (temp[i] == 1)
            ++nPrimes;

    /* n == 2 produces an empty list; avoid relying on malloc(0). */
    int *primes = NULL;
    if (nPrimes > 0) {
        primes = malloc((size_t)nPrimes * sizeof *primes);
        if (primes == NULL) {
            perror("malloc");
            free(temp);
            return EXIT_FAILURE;
        }
    }

    int j = 0;
    for (int i = 2; i < n; ++i)
        if (temp[i] == 1)
            primes[j++] = i;

    printf("nPrimes= %d\n", nPrimes);
    
    /*
    printf("RESULTS\n");
    for (int i = 2; i < n; ++i)
        if (temp[i] == 1)
            printf("%d, ", i);
    printf("\n");
    printf("nPrimes= %d\n", nPrimes);
    */

    printf("PRIMES ARRAY:\n");
    for (int i = 0; i < nPrimes; ++i)
        printf("%d, ", primes[i]);
    printf("\n");

    free(temp);
    free(primes);
    return EXIT_SUCCESS;
}
