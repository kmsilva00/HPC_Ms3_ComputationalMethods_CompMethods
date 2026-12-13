#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "config.h"

void config_init(Config *cfg)
{
    memset(cfg, 0, sizeof *cfg);
}

static char *trim(char *s)
{
    while (isspace((unsigned char)*s)) s++;
    char *end = s + strlen(s);
    while (end > s && isspace((unsigned char)end[-1])) *--end = '\0';
    return s;
}

int config_set_line(Config *cfg, const char *line)
{
    char buf[CONFIG_KEY_LEN + CONFIG_VAL_LEN + 8];
    snprintf(buf, sizeof buf, "%s", line);
    char *hash = strchr(buf, '#');
    if (hash) *hash = '\0';
    char *eq = strchr(buf, '=');
    if (!eq) return trim(buf)[0] == '\0' ? 0 : -1;
    *eq = '\0';
    const char *k = trim(buf), *v = trim(eq + 1);
    if (k[0] == '\0') return -1;
    for (int j = 0; j < cfg->n; j++)
        if (strcmp(cfg->key[j], k) == 0) {
            snprintf(cfg->val[j], CONFIG_VAL_LEN, "%s", v);
            return 0;
        }
    if (cfg->n == CONFIG_MAX_ENTRIES) return -1;
    snprintf(cfg->key[cfg->n], CONFIG_KEY_LEN, "%s", k);
    snprintf(cfg->val[cfg->n], CONFIG_VAL_LEN, "%s", v);
    cfg->n++;
    return 0;
}

int config_read_file(Config *cfg, const char *path)
{
    FILE *f = fopen(path, "r");
    if (!f) return -1;
    char line[CONFIG_KEY_LEN + CONFIG_VAL_LEN + 8];
    int lineno = 0, status = 0;
    while (fgets(line, sizeof line, f)) {
        lineno++;
        if (config_set_line(cfg, line) != 0) {
            fprintf(stderr, "%s:%d: cannot parse: %s", path, lineno, line);
            status = -1;
        }
    }
    fclose(f);
    return status;
}

static int find(Config *cfg, const char *key)
{
    for (int j = 0; j < cfg->n; j++)
        if (strcmp(cfg->key[j], key) == 0) { cfg->used[j] = 1; return j; }
    return -1;
}

double config_double(Config *cfg, const char *key, double fallback)
{
    const int j = find(cfg, key);
    if (j < 0) return fallback;
    char *end;
    const double v = strtod(cfg->val[j], &end);
    if (end == cfg->val[j] || *trim(end) != '\0') {
        fprintf(stderr, "config: '%s = %s' is not a number\n", key, cfg->val[j]);
        exit(2);
    }
    return v;
}

long config_long(Config *cfg, const char *key, long fallback)
{
    const int j = find(cfg, key);
    if (j < 0) return fallback;
    char *end;
    const long v = strtol(cfg->val[j], &end, 10);
    if (end == cfg->val[j] || *trim(end) != '\0') {
        fprintf(stderr, "config: '%s = %s' is not an integer\n", key, cfg->val[j]);
        exit(2);
    }
    return v;
}

const char *config_string(Config *cfg, const char *key, const char *fallback)
{
    const int j = find(cfg, key);
    return j < 0 ? fallback : cfg->val[j];
}

int config_report_unused(const Config *cfg)
{
    int bad = 0;
    for (int j = 0; j < cfg->n; j++)
        if (!cfg->used[j]) {
            fprintf(stderr, "config: unknown key '%s'\n", cfg->key[j]);
            bad = 1;
        }
    return bad;
}

void config_write(const Config *cfg, void *file, const char *prefix)
{
    for (int j = 0; j < cfg->n; j++)
        fprintf((FILE *)file, "%s%s = %s\n", prefix, cfg->key[j], cfg->val[j]);
}
