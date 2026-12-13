#ifndef CONFIG_H
#define CONFIG_H

#ifdef __cplusplus
extern "C" {
#endif

#define CONFIG_MAX_ENTRIES 128
#define CONFIG_KEY_LEN 64
#define CONFIG_VAL_LEN 256

typedef struct {
    int n;
    char key[CONFIG_MAX_ENTRIES][CONFIG_KEY_LEN];
    char val[CONFIG_MAX_ENTRIES][CONFIG_VAL_LEN];
    int used[CONFIG_MAX_ENTRIES];
} Config;

void config_init(Config *cfg);
int config_set_line(Config *cfg, const char *line);
int config_read_file(Config *cfg, const char *path);
double config_double(Config *cfg, const char *key, double fallback);
long config_long(Config *cfg, const char *key, long fallback);
const char *config_string(Config *cfg, const char *key, const char *fallback);
int config_report_unused(const Config *cfg);
void config_write(const Config *cfg, void *file, const char *prefix);

#ifdef __cplusplus
}
#endif

#endif
