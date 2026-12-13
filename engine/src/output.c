#include "output.h"

int csv_open(CsvOut *out, const char *path, int n, long every)
{
    out->f = fopen(path, "w");
    out->n = n;
    out->every = every > 0 ? every : 1;
    out->count = 0;
    out->rows = 0;
    return out->f ? 0 : -1;
}

void csv_comment(CsvOut *out, const char *text)
{
    fprintf(out->f, "# %s\n", text);
}

void csv_columns(CsvOut *out, const char *names)
{
    fprintf(out->f, "%s\n", names);
}

void csv_row(CsvOut *out, double t, const double x[], int mode, int is_event)
{
    if (!is_event && (out->count++ % out->every) != 0) return;
    fprintf(out->f, "%.12e", t);
    for (int j = 0; j < out->n; j++) fprintf(out->f, ",%.12e", x[j]);
    fprintf(out->f, ",%d,%d\n", mode, is_event);
    out->rows++;
}

void csv_close(CsvOut *out)
{
    if (out->f) fclose(out->f);
    out->f = NULL;
}
