#ifndef TRLED_MM_READER_H
#define TRLED_MM_READER_H

#include <stddef.h>

typedef struct {
    int n;
    size_t nnz;
    int legacy_format;
    size_t *row;
    int *col;
    double *value;
} csr_matrix;

int read_symmetric_matrix(const char *filename, csr_matrix *matrix,
                                 char *error, size_t error_size);
void free_csr_matrix(csr_matrix *matrix);

#endif
