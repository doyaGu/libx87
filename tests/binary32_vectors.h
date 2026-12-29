#ifndef LIBX87_TEST_BINARY32_VECTORS_H
#define LIBX87_TEST_BINARY32_VECTORS_H

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint32_t read_word(const unsigned char *p)
{
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
}

static int read_vectors(FILE *file, uint32_t **data, unsigned *pairs, unsigned *points)
{
    unsigned char header[12];
    if (fread(header, 1, sizeof(header), file) != sizeof(header) || memcmp(header, "B32A", 4))
        return 1;
    *pairs = read_word(header + 4);
    *points = read_word(header + 8);
    if (!*pairs || (*pairs & 1u) || !*points || *pairs > 10000000u || *points > 1000000u)
        return 1;
    const size_t words = 4u * *pairs + 22u * *points;
    *data = malloc(words * sizeof(uint32_t));
    if (!*data) return 1;
    unsigned char *bytes = (unsigned char *)*data;
    if (fread(bytes, 4, words, file) != words || fgetc(file) != EOF || ferror(file))
        return 1;
    for (size_t i = 0; i < words; ++i)
        (*data)[i] = read_word(bytes + 4 * i);
    return 0;
}

#endif /* LIBX87_TEST_BINARY32_VECTORS_H */
