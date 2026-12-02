/*
 * SAFE PRIME GENERATION AND VERIFICATION USING GMP AND LIBSODIUM
 * Original program: Ahmet Tekelioglu
 * Revised implementation: 2026-12-02 (POSIX threads)
 *
 * A safe prime p is a prime for which q = (p - 1) / 2 is also prime.
 * For p > 5, q is odd, so p must be congruent to 3 modulo 4.
 * We also select a generator g of the prime-order subgroup of order q,
 * NOT a primitive root of the full multiplicative group of order 2q.
 *
 * Overview:
 *   1. Generate a uniformly distributed, fixed-length binary candidate p
 *      with its high bit and low two bits set, using libsodium.
 *   2. Calculate q = (p - 1) / 2.
 *   3. Reject p or q if divisible by a small prime other than itself.
 *   4. Screen q and p with one Miller-Rabin round each, then run 127 more.
 *      Independent candidate searches use all available logical CPUs by default.
 *      Verification of an existing pair distributes rounds across workers.
 *   5. Cross-check both using GMP's built-in probable-prime function.
 *   6. Generate and verify a subgroup generator g = alpha^2 mod p.
 *
 * The Miller-Rabin test is probabilistic, not a primality certificate.
 * For a fixed odd composite n and independently uniform valid bases,
 * the probability of surviving 128 rounds is at most 4^(-128) = 2^(-256).
 * This is not a posterior probability that an accepted candidate is prime.
 * No claim is made that a custom DH group is suitable for a particular
 * protocol solely because these tests succeed.
 *
 * Build on Linux:
 *   gcc -std=c11 -O3 -Wall -Wextra -pthread rabin-miller.c -o ../rm -lsodium -lgmp
 *   For make rm, add -pthread to both compilation and linking flags.
 *   -lm is no longer needed. Progress is reported every 60 seconds.
 *
 * Examples (from the source directory):
 *   ../rm -h
 *   ../rm -b 32                 # Small demonstration; NOT secure for DH
 *   ../rm -b 5184               # Generate using all available logical CPUs
 *   ../rm -b 5184 -t 4          # Limit to four worker threads
 *   ../rm --verify 17           # Verify hex p = 0x17 = 23
 *   ../rm --verify 17 -g 4      # Also verify the supplied hex generator
 *
 * References:
 *   https://csrc.nist.gov/pubs/fips/186-5/final (Appendix B.3.1)
 *   https://gmplib.org/manual/Integer-Import-and-Export
 *   https://gmplib.org/manual/Number-Theoretic-Functions
 *   https://doc.libsodium.org/generating_random_data
 *   https://datatracker.ietf.org/doc/html/rfc7919
 *   https://gmplib.org/manual/Reentrancy
 *   https://doc.libsodium.org/usage
 *   https://man7.org/linux/man-pages/man2/sched_setaffinity.2.html
 */

#define _GNU_SOURCE
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <getopt.h>
#include <inttypes.h>
#include <limits.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <pthread.h>
#include <stdatomic.h>
#include <unistd.h>
#ifdef __linux__
#include <sched.h>
#endif
#include <gmp.h>
#include <sodium.h>

#define DEFAULT_BITS     5184U  /* 648 bytes = 1296 hexadecimal digits. */
#define MIN_BITS            3U  /* Smallest supported safe prime is 7. */
#define MAX_BITS        65536U  /* Practical input limit, not a security recommendation. */
#define PRIMESCEILING   10000U  /* Exclusive upper limit of the trial-division sieve. */
#define RABINMILLERLIM    128U  /* Actual independent random-base rounds per candidate. */
#define GMP_CHECK_REPS     64   /* GMP's reps parameter; not necessarily 64 MR rounds. */
#define PROGRESS_SECONDS   60   /* Progress is written to stderr, not stdout. */

_Static_assert(CHAR_BIT == 8, "This implementation requires eight-bit bytes");

/* Fail explicitly on allocation failure. GMP also treats allocation
 * failure as fatal by default. Never continue with an incomplete test. */
static void *checkedMalloc(size_t size)
{
    void *ptr = malloc(size);
    if (ptr == NULL) {
        perror("malloc");
        exit(EXIT_FAILURE);
    }
    return ptr;
}

/* POSIX thread calls return error numbers directly, not through errno.
 * A failed thread operation is fatal: never publish a partly tested result. */
static void checkThread(int error, const char *operation)
{
    if (error != 0) {
        fprintf(stderr, "%s: %s\n", operation, strerror(error));
        exit(EXIT_FAILURE);
    }
}

/* On Linux, count logical CPUs permitted by the process's affinity mask,
 * including cpuset restrictions. Dynamically size the mask for large hosts.
 * Fallback: number of online logical CPUs, or one if detection fails.
 * CPU time quotas (as opposed to CPU affinity) are not measured here. */
static unsigned int availableCPUs(void)
{
#ifdef __linux__
    for (int capacity = CPU_SETSIZE; capacity <= INT_MAX / 2; capacity *= 2) {
        cpu_set_t *set = CPU_ALLOC(capacity);
        if (set == NULL)
            break;
        size_t bytes = CPU_ALLOC_SIZE(capacity);
        CPU_ZERO_S(bytes, set);
        int rc = sched_getaffinity(0, bytes, set);
        int error = errno;
        int count = rc == 0 ? CPU_COUNT_S(bytes, set) : 0;
        CPU_FREE(set);
        if (count > 0)
            return (unsigned int)count;
        if (rc == 0 || error != EINVAL)
            break;
    }
#endif
    long online = sysconf(_SC_NPROCESSORS_ONLN);
    return online > 0 && (unsigned long)online <= UINT_MAX ?
           (unsigned int)online : 1U;
}

static struct timespec monotonicNow(void)
{
    struct timespec now;
    if (clock_gettime(CLOCK_MONOTONIC, &now) != 0) {
        perror("clock_gettime");
        exit(EXIT_FAILURE);
    }
    return now;
}

static intmax_t elapsedSeconds(struct timespec start, struct timespec now)
{
    return (intmax_t)(now.tv_sec - start.tv_sec) -
           (now.tv_nsec < start.tv_nsec ? 1 : 0);
}

/* ----------------------------------------------------------------------
 * SIEVE OF ERATOSTHENES
 * ----------------------------------------------------------------------
 * temp[i] is 1 if i has not been eliminated, and 0 otherwise.
 * The limit is exclusive: every valid index satisfies 0 <= i < limit.
 * The caller owns the returned integer array and must free it.
 * Allocate exactly as many entries as there are small primes, rather than
 * assuming that a hardcoded array capacity agrees with PRIMESCEILING.
 */
static unsigned int *smallPrimes(unsigned int limit, size_t *count)
{
    *count = 0;
    if (limit <= 2U)
        return NULL;

    unsigned char *temp = checkedMalloc(limit * sizeof(*temp));
    memset(temp, 1, limit * sizeof(*temp));
    temp[0] = temp[1] = 0;

    /* i <= (limit - 1) / i is equivalent to i*i < limit,
     * without requiring floating point or an overflowing multiplication.
     * Starting at i*i avoids multiples already marked by smaller primes.
     * Use size_t for the multiple counter; our limit is only 10000. */
    for (unsigned int i = 2; i <= (limit - 1U) / i; ++i) {
        if (temp[i] == 0)
            continue;
        for (size_t j = (size_t)i * i; j < limit; j += i)
            temp[j] = 0;
    }

    for (unsigned int i = 2; i < limit; ++i)
        if (temp[i] != 0)
            ++*count;

    unsigned int *primes = checkedMalloc(*count * sizeof(*primes));
    size_t j = 0;
    for (unsigned int i = 2; i < limit; ++i)
        if (temp[i] != 0)
            primes[j++] = i;

    free(temp);
    return primes;
}

/* A cheap filter, NOT a complete primality test. A true return value
 * means only that no small prime divisor was found (or n equals one).
 * In particular, 2, 3, 5, etc. must not be rejected for dividing themselves.
 * mpz_divisible_ui_p avoids creating an mpz_t divisor/remainder each time. */
static bool passesTrialDivision(const mpz_t n, const unsigned int *primes,
                                size_t count)
{
    if (mpz_cmp_ui(n, 2) < 0)
        return false;
    for (size_t i = 0; i < count; ++i) {
        if (mpz_cmp_ui(n, primes[i]) == 0)
            return true;
        if (mpz_divisible_ui_p(n, primes[i]) != 0)
            return false;
    }
    return true;
}

/* ----------------------------------------------------------------------
 * RANDOM INTEGER GENERATION
 * ----------------------------------------------------------------------
 * libsodium supplies ALL random bytes. GMP performs arithmetic only.
 * There is no timestamp seed, decimal/hex string concatenation or
 * repeated sodium_init()/randombytes_close() in the search loop.
 */

/* Import bytes as an unsigned big-endian integer:
 *   count = number of bytes, order = 1 (most significant word first),
 *   size = 1 (one-byte words), endian = 1 (irrelevant for a one-byte word),
 *   nails = 0 (all eight bits of every byte participate).
 * Hexadecimal is merely an output representation of this same integer. */
static void importBytes(mpz_t result, const unsigned char *buffer, size_t size)
{
    mpz_import(result, size, 1, 1, 1, 0, buffer);
}

/* Generate p with EXACTLY 'bits' significant bits and p == 3 (mod 4).
 * The caller provides a reusable buffer of ceil(bits/8) bytes.
 * For sizes not divisible by eight, clear unused high bits before setting
 * the highest required bit. For example, 5183 bits uses 648 bytes but
 * the top bit of the first byte is zero and the next bit is one.
 * The low two bits are set because q = (p-1)/2 must be odd for p > 5.
 * Every integer satisfying these bit constraints has equal probability:
 * overwriting the fixed bits gives each allowed result the same number
 * of preimages. The constraints do not themselves prove primality.
 */
static void randomSodium(mpz_t p, unsigned int bits, unsigned char *buffer)
{
    size_t bytes = ((size_t)bits + 7U) / 8U;
    unsigned int high_bit = (bits - 1U) % 8U;

    randombytes_buf(buffer, bytes);
    buffer[0] &= (unsigned char)((1U << (high_bit + 1U)) - 1U);
    buffer[0] |= (unsigned char)(1U << high_bit);
    buffer[bytes - 1U] |= 0x03U;
    importBytes(p, buffer, bytes);
}

/* Sample uniformly from [0, bound-1], where bound > 0.
 * Using random_integer % bound would bias the distribution unless bound
 * divided the source range exactly. Instead, use rejection sampling.
 * Draw only as many bits as required for bound-1, and reject out-of-range
 * values. Every accepted integer has the same probability.
 * The expected number of draws is less than two for bound > 1.
 * This function is used for Miller-Rabin bases and generator selection.
 */
static void randomBelow(mpz_t result, const mpz_t bound)
{
    if (mpz_sgn(bound) <= 0) {
        fputs("Internal error: randomBelow requires a positive bound.\n", stderr);
        exit(EXIT_FAILURE);
    }
    if (mpz_cmp_ui(bound, 1) == 0) {
        mpz_set_ui(result, 0);
        return;
    }

    mpz_t maximum;
    mpz_init(maximum);
    mpz_sub_ui(maximum, bound, 1);
    size_t bits = mpz_sizeinbase(maximum, 2);
    mpz_clear(maximum);

    size_t bytes = (bits + 7U) / 8U;
    unsigned int high_bits = (unsigned int)((bits - 1U) % 8U) + 1U;
    unsigned char mask = (unsigned char)((1U << high_bits) - 1U);
    unsigned char *buffer = checkedMalloc(bytes);

    do {
        randombytes_buf(buffer, bytes);
        buffer[0] &= mask;
        importBytes(result, buffer, bytes);
    } while (mpz_cmp(result, bound) >= 0);

    free(buffer);
}

/* ----------------------------------------------------------------------
 * MILLER-RABIN STRONG PROBABLE-PRIME TEST
 * ----------------------------------------------------------------------
 * For an odd integer n > 3, write n-1 = 2^t * d, where d is odd.
 * For one base a in [2,n-2], calculate x = a^d mod n.
 * The round passes if x == 1 or x == n-1, or if at least one of the
 * following t-1 modular squarings produces n-1.
 * If a later square gives 1 before reaching n-1, n is composite.
 * Otherwise the absence of n-1 is also proof that n is composite.
 * A passing round merely means that this base is not a witness.
 */
static bool millerRabinRound(const mpz_t n, const mpz_t nMinus1,
                            const mpz_t d, mp_bitcnt_t t,
                            const mpz_t base, mpz_t x)
{
    /* Only ONE general modular exponentiation per round. */
    mpz_powm(x, base, d, n);
    if (mpz_cmp_ui(x, 1) == 0 || mpz_cmp(x, nMinus1) == 0)
        return true;

    /* x becomes a^(2*d), a^(4*d), ... modulo n.
     * Unlike the historical code, d is never modified. */
    for (mp_bitcnt_t i = 1; i < t; ++i) {
        mpz_mul(x, x, x);
        mpz_mod(x, x, n);
        if (mpz_cmp(x, nMinus1) == 0)
            return true;
        if (mpz_cmp_ui(x, 1) == 0)
            return false;
    }
    return false;
}

/* Return true for primes 2 and 3 or for an odd candidate passing ALL
 * requested rounds. Return false immediately upon a composite witness.
 * The earlier implementation retained a 'P' state between rounds,
 * inadvertently skipping all testing after the first successful round.
 * Here each iteration calls millerRabinRound independently; there is no
 * persistent pass flag that can bypass a subsequent witness test.
 */
static bool rabinMiller(const mpz_t n, unsigned int rounds,
                       const atomic_bool *stop)
{
    if (mpz_cmp_ui(n, 2) < 0 || rounds == 0U)
        return false;
    if (mpz_cmp_ui(n, 2) == 0 || mpz_cmp_ui(n, 3) == 0)
        return true;
    if (mpz_even_p(n))
        return false;

    mpz_t nMinus1, d, bound, base, x;
    mpz_inits(nMinus1, d, bound, base, x, (mpz_ptr)NULL);

    /* Step 1: count trailing zero bits of n-1, then divide by 2^t.
     * n-1 is nonzero and even, so mpz_scan1() returns a finite t >= 1.
     * The odd exponent d is computed ONCE and reused unmodified. */
    mpz_sub_ui(nMinus1, n, 1);
    mp_bitcnt_t t = mpz_scan1(nMinus1, 0);
    mpz_fdiv_q_2exp(d, nMinus1, t);

    /* Step 2: uniformly sample n-3 possible integers, then add two.
     * This gives [2,n-2], excluding the invalid/trivial bases 0, 1, n-1.
     * Sampling with replacement is intentional: each draw is independent;
     * we do not require all 128 bases to be distinct. */
    mpz_sub_ui(bound, n, 3);
    bool probablePrime = true;
    for (unsigned int k = 0; k < rounds; ++k) {
        /* Cooperative cancellation only between rounds. Never interrupt GMP
         * while it is operating on a private integer. */
        if (stop != NULL && atomic_load_explicit(stop, memory_order_relaxed)) {
            probablePrime = false;
            break;
        }
        randomBelow(base, bound);
        mpz_add_ui(base, base, 2);
        if (!millerRabinRound(n, nMinus1, d, t, base, x)) {
            probablePrime = false;
            break;
        }
    }

    mpz_clears(nMinus1, d, bound, base, x, (mpz_ptr)NULL);
    return probablePrime;
}

/* ----------------------------------------------------------------------
 * SAFE PRIME GROUP AND GENERATOR VERIFICATION
 * ----------------------------------------------------------------------
 * With p = 2q+1 and p and q prime, the nonzero residues modulo p form
 * a cyclic group of order 2q. Its quadratic residues form the subgroup
 * of prime order q. Squaring a nonzero element alpha gives a member of
 * that subgroup. Every nonidentity element in it has order q.
 * The following checks are sufficient GIVEN the primality assumptions:
 *     1 < g < p-1, and g^q mod p == 1.
 * No enumeration of g^1, g^2, ... is needed.
 * We restrict this tool to p >= 7 (q odd); p=5 is a special safe prime
 * outside this particular subgroup-generator range convention.
 */
static bool verifyGenerator(const mpz_t p, const mpz_t q, const mpz_t g)
{
    mpz_t pMinus1, x;
    mpz_inits(pMinus1, x, (mpz_ptr)NULL);
    mpz_sub_ui(pMinus1, p, 1);
    bool valid = mpz_cmp_ui(g, 1) > 0 && mpz_cmp(g, pMinus1) < 0;
    if (valid) {
        mpz_powm(x, g, q, p);
        valid = mpz_cmp_ui(x, 1) == 0;
    }
    mpz_clears(pMinus1, x, (mpz_ptr)NULL);
    return valid;
}

/* Preserve the original idea of selecting alpha randomly and squaring.
 * alpha is uniform in [2,p-2]; the excluded +/-1 would square to 1.
 * For a genuine safe prime p >= 7 this produces a nonidentity element of
 * the order-q subgroup. The caller independently verifies the result.
 */
static void selectGenerator(mpz_t g, const mpz_t p)
{
    mpz_t alpha, bound;
    mpz_inits(alpha, bound, (mpz_ptr)NULL);
    mpz_sub_ui(bound, p, 3);
    randomBelow(alpha, bound);
    mpz_add_ui(alpha, alpha, 2);
    mpz_powm_ui(g, alpha, 2, p);
    mpz_clears(alpha, bound, (mpz_ptr)NULL);
}

/* A second implementation of probable-prime testing helps detect errors
 * in our own Miller-Rabin logic. GMP shares the underlying arithmetic,
 * so this is not a completely independent implementation or a proof.
 * GMP's return value 0 means composite, 1 probable prime, 2 definite prime.
 * Modern GMP may use BPSW and a version-dependent number of MR rounds;
 * the reps parameter is deliberately not described as an exact round count.
 */
static bool gmpCrossCheck(const mpz_t p, const mpz_t q)
{
    return mpz_probab_prime_p(q, GMP_CHECK_REPS) > 0 &&
           mpz_probab_prime_p(p, GMP_CHECK_REPS) > 0;
}

/* ----------------------------------------------------------------------
 * COMMAND-LINE INTERFACE
 * ---------------------------------------------------------------------- */
static void print_usage(FILE *out, const char *program)
{
    fprintf(out,
        "Usage: %s [-b BITS] [-t THREADS] | --verify HEX [-g HEX] [-t THREADS]\n"
        "Generate or verify probable safe primes using GMP and libsodium.\n\n"
        "Options:\n"
        "  -b, --bits BITS       Exact length of generated p (%u..%u; default %u).\n"
        "  -v, --verify HEX      Verify existing hexadecimal p (optional 0x prefix).\n"
        "  -g, --generator HEX   Also verify existing hexadecimal g; requires -v.\n"
        "  -t, --threads N      Use N workers (default: all available logical CPUs).\n"
        "  -h, --help            Display this help and exit.\n\n"
        "Each nontrivial probable prime passes %u Miller-Rabin rounds and a GMP cross-check.\n"
        "Verification supports odd safe-prime candidates p >= 7, up to %u bits.\n"
        "Small bit lengths are for testing only, not cryptographic use.\n"
        "Search progress is reported once every 60 seconds.\n\n"
        "Examples:\n"
        "  %s -b 32\n"
        "  %s -b 5184\n"
        "  %s --verify 17 -g 4\n",
        program, MIN_BITS, MAX_BITS, DEFAULT_BITS, RABINMILLERLIM,
        MAX_BITS, program, program, program);
}

/* Strictly parse an unsigned decimal bit length: reject signs, spaces,
 * trailing characters, overflow and values outside the documented range. */
static bool parseBits(const char *text, unsigned int *bits)
{
    if (*text == '\0' || strspn(text, "0123456789") != strlen(text))
        return false;
    errno = 0;
    char *end;
    unsigned long n = strtoul(text, &end, 10);
    if (errno != 0 || *end != '\0' || n < MIN_BITS || n > MAX_BITS)
        return false;
    *bits = (unsigned int)n;
    return true;
}

/* Optional override for benchmarking or leaving CPUs available to other jobs. */
static bool parseThreads(const char *text, unsigned int *threads)
{
    if (*text == '\0' || strspn(text, "0123456789") != strlen(text))
        return false;
    errno = 0;
    char *end;
    unsigned long n = strtoul(text, &end, 10);
    if (errno != 0 || *end != '\0' || n == 0 || n > UINT_MAX)
        return false;
    *threads = (unsigned int)n;
    return true;
}

/* GMP accepts some whitespace in strings. Check the syntax ourselves so
 * that command-line input cannot silently contain malformed hex digits.
 * Both bare hex and a conventional 0x/0X prefix are accepted. */
static bool parseHex(mpz_t n, const char *text)
{
    if (text[0] == '0' && (text[1] == 'x' || text[1] == 'X'))
        text += 2;
    size_t len = strlen(text);
    if (len == 0 || len > (MAX_BITS + 3U) / 4U ||
        strspn(text, "0123456789abcdefABCDEF") != len)
        return false;
    return mpz_set_str(n, text, 16) == 0 && mpz_sizeinbase(n, 2) <= MAX_BITS;
}

/* The generated parameters are public domain parameters, not private DH
 * exponents. Display decimal and hexadecimal forms for convenient reuse.
 * Hex output is not left-padded: bit length determines the integer size. */
static void printParameters(const mpz_t p, const mpz_t q, const mpz_t g,
                            bool haveGenerator)
{
    printf("p bits = %zu\n", mpz_sizeinbase(p, 2));
    printf("q bits = %zu\n", mpz_sizeinbase(q, 2));
    gmp_printf("p (decimal) = %Zd\nq (decimal) = %Zd\n", p, q);
    gmp_printf("p (hex) = %Zx\nq (hex) = %Zx\n", p, q);
    if (haveGenerator) {
        gmp_printf("g (decimal) = %Zd\ng (hex) = %Zx\n", g, g);
        puts("Generator: verified for the prime-order subgroup of order q.");
    }
    printf("Result: probable safe prime (%u MR rounds per nontrivial prime; GMP cross-check passed).\n",
           RABINMILLERLIM);
}

/* Verify a known candidate using a shared work queue. Each job is one
 * independently sampled MR round or one GMP cross-check. The inputs p and q
 * are immutable until every worker has joined; all GMP scratch is private.
 * The two initial screening rounds are performed by the caller. */
#define VERIFY_MR_JOBS (2U * (RABINMILLERLIM - 1U))
#define VERIFY_JOBS (VERIFY_MR_JOBS + 2U)

typedef struct {
    mpz_srcptr p, q;
    atomic_uint next;
    atomic_bool failed;
} VerifyWork;

static void *verifyWorker(void *argument)
{
    VerifyWork *work = argument;
    while (!atomic_load_explicit(&work->failed, memory_order_relaxed)) {
        unsigned int job = atomic_fetch_add_explicit(&work->next, 1U,
                                                      memory_order_relaxed);
        if (job >= VERIFY_JOBS)
            break;
        bool ok;
        if (job < VERIFY_MR_JOBS) {
            mpz_srcptr n = job % 2U == 0 ? work->q : work->p;
            ok = rabinMiller(n, 1U, &work->failed);
        } else {
            mpz_srcptr n = job == VERIFY_MR_JOBS ? work->q : work->p;
            ok = mpz_probab_prime_p(n, GMP_CHECK_REPS) > 0;
        }
        if (!ok)
            atomic_store_explicit(&work->failed, true, memory_order_relaxed);
    }
    return NULL;
}

static bool parallelVerify(const mpz_t p, const mpz_t q, unsigned int threads)
{
    VerifyWork work = { .p = p, .q = q };
    atomic_init(&work.next, 0U);
    atomic_init(&work.failed, false);
    pthread_t *workers = calloc(threads, sizeof(*workers));
    if (workers == NULL) {
        perror("calloc (workers)");
        exit(EXIT_FAILURE);
    }
    for (unsigned int i = 0; i < threads; ++i)
        checkThread(pthread_create(&workers[i], NULL, verifyWorker, &work),
                    "pthread_create (verification)");
    for (unsigned int i = 0; i < threads; ++i)
        checkThread(pthread_join(workers[i], NULL), "pthread_join (verification)");
    free(workers);
    /* No acceptance unless every job was completed successfully. */
    return !atomic_load_explicit(&work.failed, memory_order_relaxed) &&
           atomic_load_explicit(&work.next, memory_order_relaxed) >= VERIFY_JOBS;
}

/* Verify supplied parameters without performing a new safe-prime search.
 * Derive q from p; test both. If no g is provided, do not invent or replace
 * the historical generator. Exit failure if any requested check fails. */
static int verifyParameters(const char *pText, const char *gText,
                            const unsigned int *primes, size_t count,
                            unsigned int threads)
{
    mpz_t p, q, g;
    mpz_inits(p, q, g, (mpz_ptr)NULL);
    int result = EXIT_FAILURE;

    if (!parseHex(p, pText) || mpz_cmp_ui(p, 7) < 0 || mpz_fdiv_ui(p, 4) != 3) {
        fputs("Invalid p: expected hexadecimal p >= 7 with p = 3 (mod 4).\n", stderr);
        goto cleanup;
    }
    if (gText != NULL && !parseHex(g, gText)) {
        fputs("Invalid hexadecimal generator.\n", stderr);
        goto cleanup;
    }

    mpz_sub_ui(q, p, 1);
    mpz_fdiv_q_2exp(q, q, 1);
    if (!passesTrialDivision(q, primes, count) || !rabinMiller(q, 1U, NULL)) {
        fputs("Verification failed: q is composite.\n", stderr);
        goto cleanup;
    }
    if (!passesTrialDivision(p, primes, count) || !rabinMiller(p, 1U, NULL)) {
        fputs("Verification failed: p is composite.\n", stderr);
        goto cleanup;
    }
    if (!parallelVerify(p, q, threads)) {
        fputs("Verification failed: Miller-Rabin or GMP rejected p or q.\n", stderr);
        goto cleanup;
    }
    if (gText != NULL && !verifyGenerator(p, q, g)) {
        fputs("Verification failed: g does not generate the required subgroup.\n", stderr);
        goto cleanup;
    }
    printParameters(p, q, g, gText != NULL);
    result = EXIT_SUCCESS;

cleanup:
    mpz_clears(p, q, g, (mpz_ptr)NULL);
    return result;
}

/* ----------------------------------------------------------------------
 * PARALLEL SAFE-PRIME SEARCH
 * ----------------------------------------------------------------------
 * Persistent workers each generate independent candidates and own all GMP
 * variables and random byte buffers. They share only the immutable sieve,
 * an atomic stop flag/counter and a mutex-protected result. There are no
 * nested thread pools, so rejected candidates do not waste many cores.
 */
typedef enum { SEARCH_RUNNING, SEARCH_FOUND, SEARCH_ERROR } SearchStatus;

typedef struct {
    unsigned int bits;
    const unsigned int *primes;
    size_t count;
    atomic_bool stop;
    _Atomic uint64_t candidates;
    pthread_mutex_t lock;
    pthread_cond_t changed;
    SearchStatus status;
    const char *error;
    mpz_t p, q, g;
} SearchWork;

/* Count generated candidates across all workers. A CAS prevents wraparound
 * even if many threads reach the counter at the same time. */
static bool countCandidate(SearchWork *work)
{
    uint64_t old = atomic_load_explicit(&work->candidates, memory_order_relaxed);
    do {
        if (old == UINT64_MAX)
            return false;
    } while (!atomic_compare_exchange_weak_explicit(&work->candidates, &old,
                  old + 1U, memory_order_relaxed, memory_order_relaxed));
    return true;
}

/* Publish exactly one successful result. Any observed internal validation
 * error takes precedence over a successful result, even during shutdown. */
static void finishSearch(SearchWork *work, const char *error,
                         const mpz_t p, const mpz_t q, const mpz_t g)
{
    checkThread(pthread_mutex_lock(&work->lock), "pthread_mutex_lock");
    if (error != NULL) {
        work->status = SEARCH_ERROR;
        work->error = error;
    } else if (work->status == SEARCH_RUNNING) {
        mpz_set(work->p, p);
        mpz_set(work->q, q);
        mpz_set(work->g, g);
        work->status = SEARCH_FOUND;
    }
    atomic_store_explicit(&work->stop, true, memory_order_relaxed);
    checkThread(pthread_cond_signal(&work->changed), "pthread_cond_signal");
    checkThread(pthread_mutex_unlock(&work->lock), "pthread_mutex_unlock");
}

static void *searchWorker(void *argument)
{
    SearchWork *work = argument;
    mpz_t p, q, g;
    mpz_inits(p, q, g, (mpz_ptr)NULL);
    unsigned char *buffer = checkedMalloc(((size_t)work->bits + 7U) / 8U);

    while (!atomic_load_explicit(&work->stop, memory_order_relaxed)) {
        randomSodium(p, work->bits, buffer);
        if (!countCandidate(work)) {
            finishSearch(work, "Candidate counter exhausted.", p, q, g);
            break;
        }
        mpz_sub_ui(q, p, 1);
        mpz_fdiv_q_2exp(q, q, 1);

        /* First screen BOTH numbers cheaply. Avoid spending 128 rounds on
         * q when p can be rejected by a single witness (and vice versa). */
        if (!passesTrialDivision(q, work->primes, work->count) ||
            !passesTrialDivision(p, work->primes, work->count))
            continue;
        if (!rabinMiller(q, 1U, &work->stop) ||
            !rabinMiller(p, 1U, &work->stop) ||
            !rabinMiller(q, RABINMILLERLIM - 1U, &work->stop) ||
            !rabinMiller(p, RABINMILLERLIM - 1U, &work->stop))
            continue;
        if (atomic_load_explicit(&work->stop, memory_order_relaxed))
            break;
        /* Full validation is mandatory before publication. */
        if (!gmpCrossCheck(p, q)) {
            finishSearch(work, "GMP cross-check disagreed with Miller-Rabin.", p, q, g);
            break;
        }
        selectGenerator(g, p);
        if (!verifyGenerator(p, q, g)) {
            finishSearch(work, "Generated subgroup parameter failed verification.", p, q, g);
            break;
        }
        finishSearch(work, NULL, p, q, g);
        break;
    }
    free(buffer);
    mpz_clears(p, q, g, (mpz_ptr)NULL);
    return NULL;
}

/* Main thread is a sleeping coordinator, not another CPU-bound worker.
 * Its monotonic timed condition wait produces exactly one aggregate progress
 * report per 60-second interval, even if workers are inside long MR rounds.
 * A successful worker signals immediately, so completion never waits for
 * the next report. All workers are joined before printing final parameters. */
static int generateParameters(unsigned int bits, const unsigned int *primes,
                              size_t count, unsigned int threads)
{
    SearchWork work = { .bits = bits, .primes = primes, .count = count,
                        .status = SEARCH_RUNNING, .error = NULL };
    atomic_init(&work.stop, false);
    atomic_init(&work.candidates, 0);
    mpz_inits(work.p, work.q, work.g, (mpz_ptr)NULL);
    checkThread(pthread_mutex_init(&work.lock, NULL), "pthread_mutex_init");
    pthread_condattr_t attr;
    checkThread(pthread_condattr_init(&attr), "pthread_condattr_init");
    checkThread(pthread_condattr_setclock(&attr, CLOCK_MONOTONIC),
                "pthread_condattr_setclock");
    checkThread(pthread_cond_init(&work.changed, &attr), "pthread_cond_init");
    checkThread(pthread_condattr_destroy(&attr), "pthread_condattr_destroy");
    pthread_t *workers = calloc(threads, sizeof(*workers));
    if (workers == NULL) {
        perror("calloc (workers)");
        exit(EXIT_FAILURE);
    }
    fprintf(stderr, "Searching for a %u-bit safe prime; %zu trial divisors; %u MR rounds.\n",
            bits, count, RABINMILLERLIM);
    if (bits < 2048U)
        fputs("Warning: small demonstration parameters; not for cryptographic use.\n", stderr);

    struct timespec started = monotonicNow();
    struct timespec deadline = started;
    deadline.tv_sec += PROGRESS_SECONDS;
    for (unsigned int i = 0; i < threads; ++i)
        checkThread(pthread_create(&workers[i], NULL, searchWorker, &work),
                    "pthread_create (search)");

    checkThread(pthread_mutex_lock(&work.lock), "pthread_mutex_lock");
    while (work.status == SEARCH_RUNNING) {
        int rc = pthread_cond_timedwait(&work.changed, &work.lock, &deadline);
        if (rc != ETIMEDOUT)
            checkThread(rc, "pthread_cond_timedwait");
        if (rc == ETIMEDOUT && work.status == SEARCH_RUNNING) {
            struct timespec now = monotonicNow();
            intmax_t elapsed = elapsedSeconds(started, now);
            fprintf(stderr, "Progress: %" PRIu64 " candidates; %jd seconds elapsed.\n",
                    atomic_load_explicit(&work.candidates, memory_order_relaxed), elapsed);
            /* Keep the original cadence; skip missed reports if descheduled. */
            deadline = started;
            deadline.tv_sec += (elapsed / PROGRESS_SECONDS + 1) * PROGRESS_SECONDS;
        }
    }
    checkThread(pthread_mutex_unlock(&work.lock), "pthread_mutex_unlock");
    for (unsigned int i = 0; i < threads; ++i)
        checkThread(pthread_join(workers[i], NULL), "pthread_join (search)");
    free(workers);

    int result = EXIT_FAILURE;
    if (work.status == SEARCH_FOUND) {
        printf("Candidates tested = %" PRIu64 "\n",
               atomic_load_explicit(&work.candidates, memory_order_relaxed));
        printf("Elapsed seconds = %jd\n", elapsedSeconds(started, monotonicNow()));
        printParameters(work.p, work.q, work.g, true);
        result = EXIT_SUCCESS;
    } else {
        fprintf(stderr, "Error: %s\n", work.error);
    }
    checkThread(pthread_cond_destroy(&work.changed), "pthread_cond_destroy");
    checkThread(pthread_mutex_destroy(&work.lock), "pthread_mutex_destroy");
    mpz_clears(work.p, work.q, work.g, (mpz_ptr)NULL);
    return result;
}

int main(int argc, char *argv[])
{
    unsigned int bits = DEFAULT_BITS;
    unsigned int threads = 0; /* 0 = automatic CPU detection. */
    bool bitsSpecified = false;
    const char *pText = NULL, *gText = NULL;
    static const struct option options[] = {
        {"bits", required_argument, NULL, 'b'},
        {"verify", required_argument, NULL, 'v'},
        {"generator", required_argument, NULL, 'g'},
        {"threads", required_argument, NULL, 't'},
        {"help", no_argument, NULL, 'h'},
        {NULL, 0, NULL, 0}
    };

    int opt;
    while ((opt = getopt_long(argc, argv, "b:v:g:t:h", options, NULL)) != -1) {
        switch (opt) {
        case 'b':
            if (!parseBits(optarg, &bits)) {
                fputs("Invalid bit length.\n", stderr);
                print_usage(stderr, argv[0]);
                return EXIT_FAILURE;
            }
            bitsSpecified = true;
            break;
        case 'v': pText = optarg; break;
        case 'g': gText = optarg; break;
        case 't':
            if (!parseThreads(optarg, &threads)) {
                fputs("Invalid thread count.\n", stderr);
                return EXIT_FAILURE;
            }
            break;
        case 'h': print_usage(stdout, argv[0]); return EXIT_SUCCESS;
        default: print_usage(stderr, argv[0]); return EXIT_FAILURE;
        }
    }
    if (optind != argc || (gText != NULL && pText == NULL) ||
        (bitsSpecified && pText != NULL)) {
        print_usage(stderr, argv[0]);
        return EXIT_FAILURE;
    }

    /* Initialise libsodium exactly once. Both 0 (newly initialised) and 1
     * (already initialised) are successes; a negative result is fatal. */
    if (sodium_init() < 0) {
        fputs("libsodium initialisation failed.\n", stderr);
        return EXIT_FAILURE;
    }

    unsigned int available = availableCPUs();
    fprintf(stderr, "Available logical CPUs: %u\n", available);
    if (threads > available) {
        fprintf(stderr, "Requested %u threads, but only %u logical CPUs are available.\n",
                threads, available);
        return EXIT_FAILURE;
    }
    if (threads == 0)
        threads = available;
    /* Verification has a finite number of independent jobs. */
    if (pText != NULL && threads > VERIFY_JOBS)
        threads = VERIFY_JOBS;
    fprintf(stderr, "Using %u POSIX worker threads.\n", threads);
    size_t count;
    unsigned int *primes = smallPrimes(PRIMESCEILING, &count);
    int status = pText != NULL ? verifyParameters(pText, gText, primes, count, threads)
                              : generateParameters(bits, primes, count, threads);
    free(primes);
    return status;
}
