#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "lodepng.h"
#define BOX_WIN         15
#define LAND_BRIGHT     80.0f
#define LAND_MIN_BLOB   500
#define SAT_THRESH      10.0f
#define DILATE_RADIUS   3
#define CONTRAST_THRESH 15.0f
#define MIN_BLOB        2
#define MAX_BLOB        500
#define MAX_ASPECT      6.0f
#define MIN_FILL        0.10f
#define BORDER          8

/* ---------------------------------------------------------------- I/O */
unsigned char* load_png(const char* fn, unsigned int* w, unsigned int* h)
{
    unsigned char* img = NULL;
    unsigned int e = lodepng_decode32_file(&img, w, h, fn);
    if (e) printf("load error %u: %s\n", e, lodepng_error_text(e));
    return img;
}

void write_png(const char* fn, const unsigned char* img,
               unsigned int w, unsigned int h)
{
    unsigned char* png = NULL; size_t sz = 0;
    unsigned int e = lodepng_encode32(&png, &sz, img, w, h);
    if (e) printf("write error %u: %s\n", e, lodepng_error_text(e));
    else   lodepng_save_file(png, sz, fn);
    free(png);
}

/* ---------------------------------------------------------------- RGBA -> gray */
static void rgba_to_gray(const unsigned char* src, float* dst, unsigned int n)
{
    for (unsigned int i = 0; i < n; i++)
        dst[i] = (src[i*4]*299u + src[i*4+1]*587u + src[i*4+2]*114u) / 1000.0f;
}

/* ---------------------------------------------------------------- насыщенность пикселя */
static float pixel_sat(const unsigned char* p)
{
    float rg = fabsf((float)p[0]-(float)p[1]);
    float rb = fabsf((float)p[0]-(float)p[2]);
    float gb = fabsf((float)p[1]-(float)p[2]);
    return (rg+rb+gb)/3.0f;
}
                                         */
static void gauss_blur(const float* src, float* dst,
                       unsigned int w, unsigned int h)
{
    memcpy(dst, src, w*h*sizeof(float));
    for (unsigned int i = 1; i < h-1; i++)
        for (unsigned int j = 1; j < w-1; j++)
            dst[w*i+j] =
                0.075f*src[w*(i-1)+(j-1)] + 0.124f*src[w*(i-1)+j] + 0.075f*src[w*(i-1)+(j+1)] +
                0.124f*src[w* i   +(j-1)] + 0.204f*src[w* i   +j] + 0.124f*src[w* i   +(j+1)] +
                0.075f*src[w*(i+1)+(j-1)] + 0.124f*src[w*(i+1)+j] + 0.075f*src[w*(i+1)+(j+1)];
}

static void box_filter_reflect(const float* src, float* dst,
                                unsigned int W, unsigned int H, int win)
{
    int half = win / 2;
    /* --- горизонтальный проход --- */
    float* row_sum = (float*)malloc(W * H * sizeof(float));
    for (unsigned int i = 0; i < H; i++) {
        /* бегущая сумма по строке */
        double s = 0.0;
        /* начальное окно [-half .. half-1] с reflect-паддингом */
        for (int dj = -half; dj < half; dj++) {
            int j = dj < 0 ? -dj - 1 : dj;          /* reflect */
            if (j >= (int)W) j = 2*(int)W - j - 2;
            s += src[i*W+(unsigned int)j];
        }
        for (unsigned int j = 0; j < W; j++) {
            /* добавляем правый край окна */
            int jadd = (int)j + half;
            if (jadd >= (int)W) jadd = 2*(int)W - jadd - 2;
            if (jadd < 0) jadd = -jadd - 1;
            s += src[i*W+(unsigned int)jadd];
            row_sum[i*W+j] = (float)(s / win);
            /* убираем левый край */
            int jrem = (int)j - half;
            if (jrem < 0) jrem = -jrem - 1;
            if (jrem >= (int)W) jrem = 2*(int)W - jrem - 2;
            s -= src[i*W+(unsigned int)jrem];
        }
    }
    /* --- вертикальный проход --- */
    for (unsigned int j = 0; j < W; j++) {
        double s = 0.0;
        for (int di = -half; di < half; di++) {
            int i = di < 0 ? -di - 1 : di;
            if (i >= (int)H) i = 2*(int)H - i - 2;
            s += row_sum[(unsigned int)i*W+j];
        }
        for (unsigned int i = 0; i < H; i++) {
            int iadd = (int)i + half;
            if (iadd >= (int)H) iadd = 2*(int)H - iadd - 2;
            if (iadd < 0) iadd = -iadd - 1;
            s += row_sum[(unsigned int)iadd*W+j];
            dst[i*W+j] = (float)(s / win);
            int irem = (int)i - half;
            if (irem < 0) irem = -irem - 1;
            if (irem >= (int)H) irem = 2*(int)H - irem - 2;
            s -= row_sum[(unsigned int)irem*W+j];
        }
    }
    free(row_sum);
}

static int bfs(unsigned char* vis, const unsigned char* bin,
               int* queue, unsigned int w, unsigned int h,
               unsigned int si, unsigned int sj,
               int* mini, int* maxi, int* minj, int* maxj)
{
    static const int DI[4]={-1,1, 0,0};
    static const int DJ[4]={ 0,0,-1,1};
    int head=0,tail=0,size=0;
    *mini=*maxi=(int)si; *minj=*maxj=(int)sj;
    vis[si*w+sj]=1; queue[tail++]=(int)(si*w+sj);
    while (head<tail) {
        int cur=queue[head++]; size++;
        int ci=cur/(int)w, cj=cur%(int)w;
        if (ci<*mini) *mini=ci;
        if (ci>*maxi) *maxi=ci;
        if (cj<*minj) *minj=cj;
        if (cj>*maxj) *maxj=cj;
        for (int d=0; d<4; d++) {
            int ni=ci+DI[d], nj=cj+DJ[d];
            if (ni<0||ni>=(int)h||nj<0||nj>=(int)w) continue;
            unsigned int ni2=(unsigned int)ni*w+(unsigned int)nj;
            if (!vis[ni2]&&bin[ni2]) { vis[ni2]=1; queue[tail++]=(int)ni2; }
        }
    }
    return size;
}

static void build_land_mask(const float* blurred, const unsigned char* rgba,
                            unsigned char* out_land,
                            unsigned int w, unsigned int h)
{
    unsigned int total = w*h;
    unsigned char* bright = (unsigned char*)calloc(total, 1);
    for (unsigned int k=0; k<total; k++)
        bright[k] = (blurred[k] > LAND_BRIGHT) ? 1 : 0;

    unsigned char* vis = (unsigned char*)calloc(total, 1);
    int* queue = (int*)malloc(total*sizeof(int));
    for (unsigned int i=0; i<h; i++)
        for (unsigned int j=0; j<w; j++) {
            if (vis[i*w+j]||!bright[i*w+j]) continue;
            int mi,ma,mj,mja;
            int sz = bfs(vis,bright,queue,w,h,i,j,&mi,&ma,&mj,&mja);
            if (sz < LAND_MIN_BLOB)
                for (int q=0; q<sz; q++) bright[queue[q]]=0;
        }
    free(vis); free(queue);

    unsigned char* land_raw = (unsigned char*)calloc(total, 1);
    for (unsigned int k=0; k<total; k++)
        land_raw[k] = (bright[k] || pixel_sat(rgba+k*4)>SAT_THRESH) ? 1 : 0;
    free(bright);

    int R = DILATE_RADIUS;
    memset(out_land, 0, total);
    for (unsigned int i=0; i<h; i++)
        for (unsigned int j=0; j<w; j++) {
            if (!land_raw[i*w+j]) continue;
            int i0=(int)i-R, i1=(int)i+R;
            int j0=(int)j-R, j1=(int)j+R;
            if (i0<0) i0=0; if (i1>=(int)h) i1=(int)h-1;
            if (j0<0) j0=0; if (j1>=(int)w) j1=(int)w-1;
            for (int di=i0; di<=i1; di++)
                for (int dj=j0; dj<=j1; dj++)
                    out_land[di*w+dj]=1;
        }
    free(land_raw);
}

static void draw_circle(unsigned char* rgba, unsigned int w, unsigned int h,
                        int cx, int cy, int r,
                        unsigned char R, unsigned char G, unsigned char B)
{
    int x=0, y=r, d=3-2*r;
    while (x<=y) {
        int pts[8][2]={{cy+y,cx+x},{cy-y,cx+x},{cy+y,cx-x},{cy-y,cx-x},
                       {cy+x,cx+y},{cy-x,cx+y},{cy+x,cx-y},{cy-x,cx-y}};
        for (int p=0; p<8; p++) {
            int pi=pts[p][0], pj=pts[p][1];
            if (pi>=0&&pi<(int)h&&pj>=0&&pj<(int)w) {
                unsigned int idx=(unsigned int)pi*w+(unsigned int)pj;
                rgba[idx*4]=R; rgba[idx*4+1]=G; rgba[idx*4+2]=B; rgba[idx*4+3]=255;
            }
        }
        if (d<0) d+=4*x+6; else { d+=4*(x-y)+10; y--; }
        x++;
    }
}

static int detect(const float* blurred, const float* loc_mean,
                  const unsigned char* land,
                  unsigned int w, unsigned int h,
                  unsigned char* out_rgba)
{
    unsigned int total = w*h;
    unsigned char* binary = (unsigned char*)calloc(total, 1);
    for (unsigned int i=BORDER; i<h-BORDER; i++)
        for (unsigned int j=BORDER; j<w-BORDER; j++) {
            unsigned int k = i*w+j;
            if (!land[k] && (blurred[k]-loc_mean[k]) > CONTRAST_THRESH)
                binary[k] = 1;
        }

    unsigned char* vis = (unsigned char*)calloc(total, 1);
    int* queue = (int*)malloc(total*sizeof(int));
    int count = 0;

    for (unsigned int i=BORDER; i<h-BORDER; i++)
        for (unsigned int j=BORDER; j<w-BORDER; j++) {
            unsigned int k = i*w+j;
            if (vis[k]||!binary[k]) continue;
            int mi,ma,mj,mja;
            int sz = bfs(vis,binary,queue,w,h,i,j,&mi,&ma,&mj,&mja);
            if (sz<MIN_BLOB||sz>MAX_BLOB) continue;
            int bh=ma-mi+1, bw2=mja-mj+1;
            float aspect=(float)(bh>bw2?bh:bw2)/(float)(bh<bw2?bh:(bw2>0?bw2:1));
            float fill=(float)sz/(float)(bh*bw2);
            if (aspect>MAX_ASPECT||fill<MIN_FILL) continue;
            count++;
            if (out_rgba) {
                int cy=(mi+ma)/2, cx=(mj+mja)/2;
                int rad=6+sz/12; if(rad>13)rad=13;
                draw_circle(out_rgba,w,h,cx,cy,rad,255,50,50);
            }
        }

    free(binary); free(vis); free(queue);
    return count;
}

int main(int argc, char* argv[])
{
    const char* in_file  = argc>1 ? argv[1] : "data.png";
    const char* out_file = argc>2 ? argv[2] : "result.png";

    unsigned int w, h;
    unsigned char* rgba = load_png(in_file, &w, &h);
    if (!rgba) { printf("Cannot read '%s'\n", in_file); return 1; }
    printf("Image: %s  (%u x %u)\n", in_file, w, h);

    unsigned int total = w*h;
    float* gray     = (float*)malloc(total*sizeof(float));
    float* blurred  = (float*)malloc(total*sizeof(float));
    float* loc_mean = (float*)malloc(total*sizeof(float));
    unsigned char* land = (unsigned char*)calloc(total, 1);

    rgba_to_gray(rgba, gray, total);
    gauss_blur(gray, blurred, w, h);
    box_filter_reflect(blurred, loc_mean, w, h, BOX_WIN);
    build_land_mask(blurred, rgba, land, w, h);

    unsigned char* out = (unsigned char*)malloc(total*4);
    memcpy(out, rgba, total*4);

    int count = detect(blurred, loc_mean, land, w, h, out);

    printf("==========================================\n");
    printf("  Detected tankers: %d\n", count);
    printf("==========================================\n");
    write_png(out_file, out, w, h);
    printf("Result saved to '%s'\n", out_file);

    free(gray); free(blurred); free(loc_mean);
    free(land); free(out); free(rgba);
    return 0;
}
