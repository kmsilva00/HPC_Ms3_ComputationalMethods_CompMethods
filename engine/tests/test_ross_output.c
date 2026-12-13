#define _POSIX_C_SOURCE 200809L
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(int argc, char **argv)
{
    if (argc != 4 && argc != 5) {
        fprintf(stderr, "Usage: %s serial.csv ross.csv samples [converters]\n", argv[0]);
        return 1;
    }
    char *end;
    long expected = strtol(argv[3], &end, 10);
    if (*end || end == argv[3] || expected < 1 || expected > INT_MAX) {
        fprintf(stderr, "Invalid sample count\n");
        return 1;
    }
    long converters = 16;
    if (argc == 5) {
        converters = strtol(argv[4], &end, 10);
        if (*end || end == argv[4] || converters < 1 || converters > (INT_MAX - 2) / 2) {
            fprintf(stderr, "Invalid converter count\n");
            return 1;
        }
    }
    int columns = 2 * (int)converters + 2;
    FILE *serial = fopen(argv[1], "r");
    FILE *ross = fopen(argv[2], "r");
    char *a = NULL, *b = NULL;
    size_t a_capacity = 0, b_capacity = 0;
    int failed = 1;
    if (!serial || !ross) {
        fprintf(stderr, "Could not open comparison CSV files\n");
        goto done;
    }
    if (getline(&a, &a_capacity, serial) < 0 || getline(&b, &b_capacity, ross) < 0 ||
        strcmp(a, b)) {
        fprintf(stderr, "CSV headers differ\n");
        goto done;
    }
    for (long row = 0; row < expected; row++) {
        if (getline(&a, &a_capacity, serial) < 0 || getline(&b, &b_capacity, ross) < 0) {
            fprintf(stderr, "Missing sample at row %ld\n", row + 1);
            goto done;
        }
        char *pa = a, *pb = b;
        for (int column = 0; column < columns; column++) {
            char *ea, *eb;
            double va = strtod(pa, &ea), vb = strtod(pb, &eb);
            int is_switch = column >= converters + 2;
            if (ea == pa || eb == pb || !isfinite(va) || !isfinite(vb) ||
                (is_switch && va != 0.0 && va != 1.0) ||
                fabs(va - vb) > (is_switch ? 0.0 : 1e-7)) {
                fprintf(stderr, "Mismatch at row %ld column %d: %.17g vs %.17g\n",
                        row + 1, column + 1, va, vb);
                goto done;
            }
            if (column < columns - 1) {
                if (*ea != ',' || *eb != ',') {
                    fprintf(stderr, "Missing CSV column at row %ld\n", row + 1);
                    goto done;
                }
                pa = ea + 1;
                pb = eb + 1;
            } else if ((*ea != '\n' && *ea != '\0') || (*eb != '\n' && *eb != '\0') ||
                       (*ea == '\n' && ea[1] != '\0') || (*eb == '\n' && eb[1] != '\0')) {
                fprintf(stderr, "Extra CSV column at row %ld\n", row + 1);
                goto done;
            }
        }
    }
    if (getline(&a, &a_capacity, serial) >= 0 || getline(&b, &b_capacity, ross) >= 0 ||
        ferror(serial) || ferror(ross)) {
        fprintf(stderr, "Unexpected extra samples or CSV read error\n");
        goto done;
    }
    printf("Compared %ld samples with serial %ld-converter output\n", expected, converters);
    failed = 0;
done:
    free(a);
    free(b);
    if (serial) fclose(serial);
    if (ross) fclose(ross);
    return failed;
}
