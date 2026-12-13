#ifndef OUTPUT_H
#define OUTPUT_H

#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    FILE *f;
    int n;
    long every;
    long count;
    long rows;
} CsvOut;

int  csv_open(CsvOut *out, const char *path, int n, long every);
void csv_comment(CsvOut *out, const char *text);
void csv_columns(CsvOut *out, const char *names);
void csv_row(CsvOut *out, double t, const double x[], int mode, int is_event);
void csv_close(CsvOut *out);

#ifdef __cplusplus
}
#endif

#endif
