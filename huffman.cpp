/*
 * 用法:
 * 压缩: huffman -c archive.huf 文件1 [文件2 ...]
 * 解压: huffman -d archive.huf [输出目录]
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <sys/stat.h>
#include <errno.h>

#ifdef _WIN32
    #include <direct.h>
    #define mkdir(path, mode) _mkdir(path)
#else
    #include <sys/types.h>
    #include <unistd.h>
#endif

#define BYTE_MAX 256
#define MAGIC_SINGLE "HUF1"
#define MAGIC_MULTI "HUF2"

/* 霍夫曼节点 */
typedef struct HuffNode {
    uint8_t byte;
    uint64_t freq;
    struct HuffNode *l, *r;
} HuffNode;

/* 编码表 */
typedef struct {
    uint64_t bits;
    int len;
} Code;

/* 最小堆 */
typedef struct {
    HuffNode *node;
    uint64_t freq;
} HeapItem;

typedef struct {
    HeapItem *data;
    int size;
    int cap;
} MinHeap;

/* 文件条目结构（多文件）*/
typedef struct {
    char *name;
    uint8_t *data;
    size_t size;
} FileEntry;

/* 自定义strdup */
static char* my_strdup(const char *s) {
    char *p = (char*)malloc(strlen(s) + 1);
    if (p) strcpy(p, s);
    return p;
}

static HuffNode* cnode(uint8_t byte, uint64_t freq) {
    HuffNode *node = (HuffNode*)malloc(sizeof(HuffNode));
    node->byte = byte;
    node->freq = freq;
    node->l = node->r = NULL;
    return node;
}

static void ftree(HuffNode *root) {
    if (!root) return;
    ftree(root->l);
    ftree(root->r);
    free(root);
}

/* 最小堆操作 */
static void mh_init(MinHeap *heap, int capacity) {
    heap->data = (HeapItem*)malloc(capacity * sizeof(HeapItem));
    heap->size = 0;
    heap->cap = capacity;
}

static void mh_swap(HeapItem *a, HeapItem *b) {
    HeapItem tmp = *a;
    *a = *b;
    *b = tmp;
}

static void mh_push(MinHeap *heap, HuffNode *node, uint64_t freq) {
    int i, p;
    if (heap->size == heap->cap) return;
    i = heap->size++;
    heap->data[i].node = node;
    heap->data[i].freq = freq;
    while (i > 0) {
        p = (i - 1) / 2;
        if (heap->data[p].freq <= heap->data[i].freq) break;
        mh_swap(&heap->data[p], &heap->data[i]);
        i = p;
    }
}

static HeapItem mh_pop(MinHeap *heap) {
    HeapItem ret = heap->data[0];
    int i = 0, l, r, smallest;
    heap->data[0] = heap->data[--heap->size];
    while (1) {
        l = i * 2 + 1;
        r = i * 2 + 2;
        smallest = i;
        if (l < heap->size && heap->data[l].freq < heap->data[smallest].freq)
            smallest = l;
        if (r < heap->size && heap->data[r].freq < heap->data[smallest].freq)
            smallest = r;
        if (smallest == i) break;
        mh_swap(&heap->data[i], &heap->data[smallest]);
        i = smallest;
    }
    return ret;
}

static void mh_free(MinHeap *heap) {
    free(heap->data);
}

static HuffNode* bhtree(uint64_t *freqs) {
    MinHeap heap;
    int i;
    HuffNode *node;
    mh_init(&heap, BYTE_MAX * 2);
    for (i = 0; i < BYTE_MAX; i++) {
        if (freqs[i] > 0) {
            node = cnode((uint8_t)i, freqs[i]);
            mh_push(&heap, node, freqs[i]);
        }
    }
    if (heap.size == 0) return NULL;
    while (heap.size > 1) {
        HeapItem a = mh_pop(&heap);
        HeapItem b = mh_pop(&heap);
        HuffNode *parent = cnode(0, a.freq + b.freq);
        parent->l = a.node;
        parent->r = b.node;
        mh_push(&heap, parent, parent->freq);
    }
    node = heap.data[0].node;
    mh_free(&heap);
    return node;
}

static void gen_codes(HuffNode *node, uint64_t bits, int len, Code *codes) {
    if (!node) return;
    if (!node->l && !node->r) {
        codes[node->byte].bits = bits;
        codes[node->byte].len = len;
        return;
    }
    gen_codes(node->l, bits << 1, len + 1, codes);
    gen_codes(node->r, (bits << 1) | 1, len + 1, codes);
}

static void enc_data(FILE *fout, const uint8_t *data, size_t size, Code *codes) {
    uint8_t bit_buf = 0;
    int bit_cnt = 0;
    size_t i;
    int j;
    for (i = 0; i < size; i++) {
        Code c = codes[data[i]];
        for (j = c.len - 1; j >= 0; j--) {
            bit_buf = (bit_buf << 1) | ((c.bits >> j) & 1);
            bit_cnt++;
            if (bit_cnt == 8) {
                fputc(bit_buf, fout);
                bit_buf = 0;
                bit_cnt = 0;
            }
        }
    }
    if (bit_cnt > 0) {
        bit_buf <<= (8 - bit_cnt);
        fputc(bit_buf, fout);
    }
}

static void dec_data(FILE *fin, FILE *fout, HuffNode *root, uint64_t orig_size) {
    HuffNode *cur = root;
    uint64_t decoded = 0;
    int byte, i, bit;
    while (decoded < orig_size && (byte = fgetc(fin)) != EOF) {
        for (i = 7; i >= 0; i--) {
            bit = (byte >> i) & 1;
            cur = (bit == 0) ? cur->l : cur->r;
            if (!cur->l && !cur->r) {
                fputc(cur->byte, fout);
                decoded++;
                if (decoded >= orig_size) break;
                cur = root;
            }
        }
    }
}

/* 解码到内存缓冲区*/
static uint8_t* dec_to_mem(FILE *fin, HuffNode *root, uint64_t size) {
    uint8_t *buf = (uint8_t*)malloc(size);
    if (!buf) return NULL;
    HuffNode *cur = root;
    uint64_t decoded = 0;
    int byte, i, bit;
    while (decoded < size && (byte = fgetc(fin)) != EOF) {
        for (i = 7; i >= 0; i--) {
            bit = (byte >> i) & 1;
            cur = (bit == 0) ? cur->l : cur->r;
            if (!cur->l && !cur->r) {
                buf[decoded++] = cur->byte;
                if (decoded >= size) break;
                cur = root;
            }
        }
    }
    return buf;
}

/* ---------- 单文件压缩 ---------- */
static int comp_single(const char *in_path, const char *out_path) {
    FILE *fin, *fout;
    uint64_t freqs[BYTE_MAX];
    int ch, i, empty;
    HuffNode *root;
    Code codes[BYTE_MAX];
    uint64_t orig_size;
    uint8_t *data;

    fin = fopen(in_path, "rb");
    if (!fin) { perror("打开输入文件失败"); return -1; }
    memset(freqs, 0, sizeof(freqs));
    while ((ch = fgetc(fin)) != EOF) freqs[ch]++;

    empty = 1;
    for (i = 0; i < BYTE_MAX; i++) if (freqs[i] > 0) { empty = 0; break; }
    if (empty) {
        fclose(fin);
        fout = fopen(out_path, "wb");
        if (!fout) { perror("创建输出文件失败"); return -1; }
        fwrite(MAGIC_SINGLE, 1, 4, fout);
        orig_size = 0;
        fwrite(&orig_size, 8, 1, fout);
        fwrite(freqs, sizeof(uint64_t), BYTE_MAX, fout);
        fclose(fout);
        printf("压缩完成: 空文件\n");
        return 0;
    }

    root = bhtree(freqs);
    if (!root) { fclose(fin); return -1; }
    memset(codes, 0, sizeof(codes));
    gen_codes(root, 0, 0, codes);

    fout = fopen(out_path, "wb");
    if (!fout) { perror("创建输出文件失败"); ftree(root); fclose(fin); return -1; }
    fwrite(MAGIC_SINGLE, 1, 4, fout);
    fseek(fin, 0, SEEK_END);
    orig_size = ftell(fin);
    rewind(fin);
    fwrite(&orig_size, 8, 1, fout);
    fwrite(freqs, sizeof(uint64_t), BYTE_MAX, fout);

    data = (uint8_t*)malloc(orig_size);
    if (!data) { ftree(root); fclose(fin); fclose(fout); return -1; }
    fread(data, 1, orig_size, fin);
    enc_data(fout, data, orig_size, codes);
    free(data);
    fclose(fin); fclose(fout);
    ftree(root);
    printf("单文件压缩完成: %s -> %s (原大小 %llu)\n", in_path, out_path, (unsigned long long)orig_size);
    return 0;
}

static int decomp_single(const char *in_path, const char *out_path) {
    FILE *fin, *fout;
    char magic[5];
    uint64_t orig_size, freqs[BYTE_MAX];
    int i, non_zero;
    HuffNode *root;

    fin = fopen(in_path, "rb");
    if (!fin) { perror("打开压缩文件失败"); return -1; }
    memset(magic, 0, 5);
    fread(magic, 1, 4, fin);
    if (strncmp(magic, MAGIC_SINGLE, 4) != 0) {
        fprintf(stderr, "错误: 不是单文件压缩格式\n");
        fclose(fin);
        return -1;
    }
    fread(&orig_size, 8, 1, fin);
    fread(freqs, sizeof(uint64_t), BYTE_MAX, fin);

    non_zero = 0;
    for (i = 0; i < BYTE_MAX; i++) if (freqs[i] > 0) { non_zero = 1; break; }
    if (!non_zero && orig_size == 0) {
        fout = fopen(out_path, "wb");
        if (fout) fclose(fout);
        fclose(fin);
        printf("解压完成: 空文件\n");
        return 0;
    }

    root = bhtree(freqs);
    if (!root) { fclose(fin); return -1; }
    fout = fopen(out_path, "wb");
    if (!fout) { perror("创建输出文件失败"); ftree(root); fclose(fin); return -1; }
    dec_data(fin, fout, root, orig_size);
    fclose(fin); fclose(fout);
    ftree(root);
    printf("单文件解压完成: %s -> %s\n", in_path, out_path);
    return 0;
}

/* ---------- 多文件压缩 ---------- */
static int comp_multi(const char *out_path, char **file_list, int file_count) {
    uint64_t freqs[BYTE_MAX];
    FileEntry *entries;
    int i, j, empty;
    HuffNode *root;
    Code codes[BYTE_MAX];
    FILE *fout;
    uint32_t name_len, file_cnt;

    memset(freqs, 0, sizeof(freqs));
    entries = (FileEntry*)malloc(file_count * sizeof(FileEntry));
    if (!entries) return -1;

    for (i = 0; i < file_count; i++) {
        const char *fname = file_list[i];
        FILE *f;
        for (j = 0; fname[j]; j++) freqs[(uint8_t)fname[j]]++;
        f = fopen(fname, "rb");
        if (!f) { perror(fname); free(entries); return -1; }
        fseek(f, 0, SEEK_END);
        entries[i].size = ftell(f);
        rewind(f);
        entries[i].data = (uint8_t*)malloc(entries[i].size);
        if (!entries[i].data) { fclose(f); free(entries); return -1; }
        fread(entries[i].data, 1, entries[i].size, f);
        fclose(f);
        for (j = 0; j < (int)entries[i].size; j++) freqs[entries[i].data[j]]++;
        entries[i].name = my_strdup(fname);
    }

    empty = 1;
    for (i = 0; i < BYTE_MAX; i++) if (freqs[i] > 0) { empty = 0; break; }
    if (empty) {
        fout = fopen(out_path, "wb");
        if (!fout) { perror("创建输出文件失败"); for (i=0;i<file_count;i++) { free(entries[i].name); free(entries[i].data); } free(entries); return -1; }
        fwrite(MAGIC_MULTI, 1, 4, fout);
        file_cnt = 0;
        fwrite(&file_cnt, 4, 1, fout);
        fwrite(freqs, sizeof(uint64_t), BYTE_MAX, fout);
        fclose(fout);
        printf("多文件压缩完成: 空归档\n");
        for (i=0;i<file_count;i++) { free(entries[i].name); free(entries[i].data); }
        free(entries);
        return 0;
    }

    root = bhtree(freqs);
    if (!root) { for (i=0;i<file_count;i++) { free(entries[i].name); free(entries[i].data); } free(entries); return -1; }
    memset(codes, 0, sizeof(codes));
    gen_codes(root, 0, 0, codes);

    fout = fopen(out_path, "wb");
    if (!fout) { perror("创建输出文件失败"); ftree(root); for (i=0;i<file_count;i++) { free(entries[i].name); free(entries[i].data); } free(entries); return -1; }
    fwrite(MAGIC_MULTI, 1, 4, fout);
    file_cnt = (uint32_t)file_count;
    fwrite(&file_cnt, 4, 1, fout);
    fwrite(freqs, sizeof(uint64_t), BYTE_MAX, fout);

    for (i = 0; i < file_count; i++) {
        name_len = (uint32_t)strlen(entries[i].name);
        fwrite(&name_len, 4, 1, fout);
        enc_data(fout, (uint8_t*)entries[i].name, name_len, codes);
        fwrite(&entries[i].size, 8, 1, fout);
        enc_data(fout, entries[i].data, entries[i].size, codes);
    }

    fclose(fout);
    ftree(root);
    for (i = 0; i < file_count; i++) { free(entries[i].name); free(entries[i].data); }
    free(entries);
    printf("多文件压缩完成: %s (%d 个文件)\n", out_path, file_count);
    return 0;
}

/* ---------- 多文件解压 ---------- */
static int decomp_multi(const char *in_path, const char *out_dir) {
    FILE *fin;
    char magic[5];
    uint32_t file_cnt;
    uint64_t freqs[BYTE_MAX];
    int i, all_zero;
    HuffNode *root;
    uint32_t name_len;
    uint64_t file_size;
    uint8_t *name_buf;
    char out_path[1024];
    FILE *fout;

    fin = fopen(in_path, "rb");
    if (!fin) { perror("打开压缩文件失败"); return -1; }
    memset(magic, 0, 5);
    fread(magic, 1, 4, fin);
    if (strncmp(magic, MAGIC_MULTI, 4) != 0) {
        fclose(fin);
        return -1; /* 不是多文件格式 */
    }
    fread(&file_cnt, 4, 1, fin);
    fread(freqs, sizeof(uint64_t), BYTE_MAX, fin);

    all_zero = 1;
    for (i = 0; i < BYTE_MAX; i++) if (freqs[i] > 0) { all_zero = 0; break; }
    if (all_zero && file_cnt == 0) {
        fclose(fin);
        printf("多文件解压完成: 空归档\n");
        return 0;
    }

    root = bhtree(freqs);
    if (!root) { fclose(fin); return -1; }

    if (out_dir) {
        mkdir(out_dir, 0755);
    }

    for (i = 0; i < (int)file_cnt; i++) {
        fread(&name_len, 4, 1, fin);
        name_buf = dec_to_mem(fin, root, name_len);
        if (!name_buf) { ftree(root); fclose(fin); return -1; }
        name_buf[name_len] = 0;
        fread(&file_size, 8, 1, fin);
        if (out_dir) {
            snprintf(out_path, sizeof(out_path), "%s/%s", out_dir, (char*)name_buf);
        } else {
            strcpy(out_path, (char*)name_buf);
        }
        fout = fopen(out_path, "wb");
        if (!fout) { perror(out_path); free(name_buf); ftree(root); fclose(fin); return -1; }
        dec_data(fin, fout, root, file_size);
        fclose(fout);
        printf(" 解压: %s\n", out_path);
        free(name_buf);
    }

    fclose(fin);
    ftree(root);
    printf("多文件解压完成，共 %u 个文件\n", file_cnt);
    return 0;
}

/* ---------- 主函数 ---------- */
static void print_usage(const char *prog) {
    fprintf(stderr, "用法:\n");
    fprintf(stderr, " 压缩: %s -c <输出文件> <输入文件1> [输入文件2 ...]\n", prog);
    fprintf(stderr, " 解压: %s -d <输入文件> [输出目录]\n", prog);
}

int main(int argc, char *argv[]) {
    clock_t start, end;
    int ret = 0;
    start = clock();
    if (argc < 3) {
        print_usage(argv[0]);
        return 1;
    }
    if (strcmp(argv[1], "-c") == 0) {
        if (argc < 4) {
            print_usage(argv[0]);
            return 1;
        }
        if (argc - 3 == 1) {
            ret = comp_single(argv[2], argv[3]);
        } else {
            ret = comp_multi(argv[2], &argv[3], argc - 3);
        }
    } else if (strcmp(argv[1], "-d") == 0) {
        const char *out_dir = (argc >= 4) ? argv[3] : NULL;
        ret = decomp_multi(argv[2], out_dir);
        if (ret != 0) {
            /* 尝试单文件解压 */
            const char *single_out = (argc >= 4) ? argv[3] : "decompressed";
            ret = decomp_single(argv[2], single_out);
        }
    } else {
        print_usage(argv[0]);
        return 1;
    }
    end = clock();
    if (ret == 0) {
        printf("耗时: %.3f 秒\n", (double)(end - start) / CLOCKS_PER_SEC);
    }
    return ret;
}
