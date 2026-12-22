#include <isa-l.h>
#include <stdlib.h>

struct isal {
    struct isal_zstream stream;
    uint32_t level, level_buf_size;
    uint8_t *level_buf;
};

const char *isal_version(void) {
#define STR2(x) #x
#define STR(x) STR2(x)
    return STR(ISAL_MAJOR_VERSION) "." STR(ISAL_MINOR_VERSION) "." STR(ISAL_PATCH_VERSION);
}

/* Never freed: the benchmark makes one of each. */
void *isal_new(uint32_t level) {
    static const uint32_t sizes[] = {ISAL_DEF_LVL0_DEFAULT, ISAL_DEF_LVL1_DEFAULT,
                                     ISAL_DEF_LVL2_DEFAULT, ISAL_DEF_LVL3_DEFAULT};
    struct isal *c = NULL;
    if (level > 3 || posix_memalign((void **)&c, 64, sizeof *c))
        return NULL;
    c->level = level;
    c->level_buf_size = sizes[level];
    c->level_buf = NULL;
    if (sizes[level] && posix_memalign((void **)&c->level_buf, 64, sizes[level]))
        return NULL;
    return c;
}

/* Compresses to raw DEFLATE, and returns the length, or 0 on failure. */
size_t isal_compress(void *p, const uint8_t *in, uint32_t len, uint8_t *out, uint32_t room) {
    struct isal *c = p;
    struct isal_zstream *s = &c->stream;
    isal_deflate_stateless_init(s);
    s->level = c->level;
    s->level_buf = c->level_buf;
    s->level_buf_size = c->level_buf_size;
    s->end_of_stream = 1;
    s->flush = NO_FLUSH;
    s->gzip_flag = IGZIP_DEFLATE;
    s->next_in = (uint8_t *)in;
    s->avail_in = len;
    s->next_out = out;
    s->avail_out = room;
    return isal_deflate_stateless(s) == COMP_OK ? s->total_out : 0;
}
