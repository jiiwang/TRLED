#include "mm_reader.h"

#include <ctype.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>

typedef struct { int row, col; double value; } entry;

static int compare_entries(const void *a, const void *b)
{
    const entry *x = a, *y = b;
    if (x->row != y->row) return (x->row > y->row) - (x->row < y->row);
    return (x->col > y->col) - (x->col < y->col);
}

static char *data_line(FILE *file, char **line, size_t *capacity)
{
    while (getline(line, capacity, file) >= 0) {
        char *text = *line;
        while (isspace((unsigned char)*text)) ++text;
        if (*text && *text != '%') return text;
    }
    return NULL;
}

void free_csr_matrix(csr_matrix *matrix)
{
    if (!matrix) return;
    free(matrix->row); free(matrix->col); free(matrix->value);
    memset(matrix, 0, sizeof(*matrix));
}

int read_symmetric_matrix(const char *filename, csr_matrix *matrix,
                                 char *error, size_t error_size)
{
    FILE *file = NULL;
    char *line = NULL;
    size_t line_capacity = 0;
    entry *entries = NULL;
    int success = 0;
    memset(matrix, 0, sizeof(*matrix));
#define FAIL(message) do { snprintf(error, error_size, "%s", message); goto cleanup; } while (0)
    file = fopen(filename, "r");
    if (!file) FAIL("cannot open matrix file");
    if (getline(&line, &line_capacity, file) < 0) FAIL("empty matrix file");
    char banner[64], object[64], format[64], field[64], symmetry[64], extra;
    int standard = !strncasecmp(line, "%%MatrixMarket", 14);
    if (standard && (sscanf(line, "%63s %63s %63s %63s %63s %c", banner, object, format,
               field, symmetry, &extra) != 5 ||
        strcasecmp(banner, "%%MatrixMarket") || strcasecmp(object, "matrix") ||
        strcasecmp(format, "coordinate")))
        FAIL("expected a Matrix Market coordinate matrix");
    if (!standard) {
        strcpy(field, "real");
        strcpy(symmetry, "symmetric");
        matrix->legacy_format = 1;
        if (fseek(file, 0, SEEK_SET) != 0) FAIL("cannot seek legacy matrix file");
    }
    int pattern = !strcasecmp(field, "pattern");
    if (!pattern && strcasecmp(field, "real") && strcasecmp(field, "integer"))
        FAIL("only real, integer, or pattern matrices are supported");
    int symmetric = !strcasecmp(symmetry, "symmetric");
    if (!symmetric && strcasecmp(symmetry, "general"))
        FAIL("only symmetric or symmetric-valued general matrices are supported");
    char *text = data_line(file, &line, &line_capacity);
    long long nrow, ncol, stored;
    if (!text || sscanf(text, "%lld %lld %lld %c", &nrow, &ncol, &stored, &extra) != 3 ||
        nrow <= 0 || nrow > INT_MAX || nrow != ncol || stored < 0)
        FAIL("invalid square matrix dimensions or entry count");
    size_t factor = symmetric ? 2 : 1;
    if ((unsigned long long)stored > SIZE_MAX / factor / sizeof(entry))
        FAIL("matrix entry count exceeds addressable storage");
    size_t capacity = (size_t)stored * factor;
    entries = malloc((capacity ? capacity : 1) * sizeof(entry));
    if (!entries) FAIL("cannot allocate matrix coordinate entries");
    size_t count = 0;
    int triangle = 0;
    for (long long k = 0; k < stored; ++k) {
        text = data_line(file, &line, &line_capacity);
        long long i, j;
        double value = 1;
        if (!text) FAIL("matrix file ends before the declared entry count");
        int fields = pattern ? sscanf(text, "%lld %lld %c", &i, &j, &extra) :
                              sscanf(text, "%lld %lld %lf %c", &i, &j, &value, &extra);
        if (fields != (pattern ? 2 : 3) || i < 1 || i > nrow || j < 1 || j > nrow ||
            !isfinite(value)) FAIL("invalid matrix index or nonfinite entry");
        if (symmetric && i != j) {
            int side = i > j ? 1 : -1;
            if (triangle && triangle != side)
                FAIL("symmetric input must store a single triangle, not both triangles");
            triangle = side;
        }
        entries[count++] = (entry){(int)i - 1, (int)j - 1, value};
        if (symmetric && i != j)
            entries[count++] = (entry){(int)j - 1, (int)i - 1, value};
    }
    if (data_line(file, &line, &line_capacity)) FAIL("entries exceed the declared count");
    qsort(entries, count, sizeof(entry), compare_entries);
    size_t unique = 0;
    for (size_t k = 0; k < count; ++k) {
        if (unique && compare_entries(entries + unique - 1, entries + k) == 0) {
            entries[unique - 1].value += entries[k].value;
            if (!isfinite(entries[unique - 1].value)) FAIL("duplicate entries overflow");
        } else entries[unique++] = entries[k];
    }
    if (!symmetric) {
        for (size_t k = 0; k < unique; ++k) {
            entry key = {entries[k].col, entries[k].row, 0};
            entry *mirror = bsearch(&key, entries, unique, sizeof(entry), compare_entries);
            if (!mirror && entries[k].value == 0) continue;
            if (!mirror || mirror->value != entries[k].value)
                FAIL("general matrix must be exactly symmetric after summing duplicates");
        }
    }
    matrix->n = (int)nrow;
    matrix->nnz = unique;
    if ((size_t)nrow + 1 > SIZE_MAX / sizeof(size_t)) FAIL("row-pointer size overflow");
    matrix->row = calloc((size_t)nrow + 1, sizeof(size_t));
    matrix->col = malloc((unique ? unique : 1) * sizeof(int));
    matrix->value = malloc((unique ? unique : 1) * sizeof(double));
    if (!matrix->row || !matrix->col || !matrix->value) FAIL("cannot allocate CSR matrix");
    for (size_t k = 0; k < unique; ++k) {
        ++matrix->row[entries[k].row + 1];
        matrix->col[k] = entries[k].col;
        matrix->value[k] = entries[k].value;
    }
    for (int i = 0; i < nrow; ++i) matrix->row[i + 1] += matrix->row[i];
    success = 1;
cleanup:
    free(entries); free(line);
    if (file) fclose(file);
    if (!success) free_csr_matrix(matrix);
    return success;
#undef FAIL
}
