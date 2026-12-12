#include <ctype.h>

/*
 * Read name comparison of "samtools sort -n" (strnum_cmp in samtools'
 * bam_sort.c, samtools >= 1.x): numbers are compared by value, ignoring
 * leading zeros; numbers of equal value continue the comparison with the
 * rest of the name.
 */
static int strnum_cmp(const char *_a, const char *_b)
{
    const unsigned char *a = (const unsigned char*)_a, *b = (const unsigned char*)_b;
    const unsigned char *pa = a, *pb = b;
    while (*pa && *pb) {
        if (!isdigit(*pa) || !isdigit(*pb)) {
            if (*pa != *pb)
                return (int)*pa - (int)*pb;
            ++pa; ++pb;
        } else {
            int diff;
            /* skip leading zeros */
            while (*pa == '0') ++pa;
            while (*pb == '0') ++pb;

            /* skip matching digits */
            while (isdigit(*pa) && *pa == *pb)
                ++pa, ++pb;

            /* mismatch: the longer number is larger, else the first differing digit */
            diff = (int)*pa - (int)*pb;
            while (isdigit(*pa) && isdigit(*pb))
                ++pa, ++pb;

            if (isdigit(*pa))
                return 1;
            else if (isdigit(*pb))
                return -1;
            else if (diff)
                return diff;
        }
    }
    return *pa? 1 : *pb? -1 : 0;
}
