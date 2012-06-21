/*   gbyte.c   */

#include <stdio.h>
#include <limits.h>

#define BITS_PER_WORD 64

#if defined(CRAY)
#define MASK 18446744073709551615     /* Mask of sword bits */
#elif defined(RS6K)
#define MASK 18446744073709551615ll   /* Mask of sword bits */
#elif defined(DEC)
#define MASK 18446744073709551615U    /* Mask of sword bits */
#elif defined(VPP)
#define MASK 18446744073709551615ULL  /* Mask of sword bits */
#elif defined(SUN)
#define MASK 18446744073709551615ULL  /* Mask of sword bits */
#elif defined(HPPA)
#define MASK 18446744073709551615ULL  /* Mask of sword bits */
#elif defined(SX4)
#define MASK 18446744073709551615     /* Mask of sword bits */
#else
#define MASK 18446744073709551615     /* Mask of sword bits */
#endif

#if defined(CRAY)
 /* Upper Case */
#define gbytes GBYTES_MF
#define sbytes SBYTES_MF
#define gbyte GBYTE_MF
#define sbyte SBYTE_MF
#define gsbytes GSBYTES_MF
#elif defined(HPPA)
 /* no need to translate symbols for SPP */
#define gbytes gbytes_mf
#define sbytes sbytes_mf
#define gbyte gbyte_mf
#define sbyte sbyte_mf
#define gsbytes gsbytes_mf
#else
 /* Add underscore to lower case */
#define gbytes gbytes_mf_
#define sbytes sbytes_mf_
#define gbyte gbyte_mf_
#define sbyte sbyte_mf_
#define gsbytes gsbytes_mf_
#endif


#if defined(HPPA)
typedef long long int  ftn_int8;
typedef long long int  ftn_int;
#elif defined(SX4)
typedef long long int  ftn_int8;
typedef int            ftn_int;
#else
typedef long long int  ftn_int8;
typedef long int       ftn_int;
#endif


/* Tools for storage/retrieval of arbitrary size bytes from 32/64 bit words
   (note - this version is not currently (6/30/88) described in the
    gbytes document)
    Modified by Arne Jorgensen 12-April-1991 (Sun)

    gbytes(p,u,q,b,s,n)
    gbyte (p,u,q,b)
    sbytes(p,u,q,b,s,n)
    sbyte (p,u,q,b)

             q >= 0     number of bits to be skipped preceeding first byte in p
      0 <    b < sword  byte size
             s >= 0     number of bits to be skipped between bytes
             n >= 0     number of bytes to be packed/unpacked

    gbytes unpacks n b bit bytes from p into u, starting by skipping
         q bits in p, then skipping s bits between bytes.
    gbyte unpacks one such byte.
    sbytes   packs n b bit bytes from u into p, starting by skipping
         q bits in p, then skipping s bits between bytes.
    sbyte  packs one such byte. */


# define SWORD BITS_PER_WORD             /* Word size in bits */
# define G1BYTE(p,q,b) ((b==BITS_PER_WORD ? MASK : ~(MASK<<b)) & (p>>(SWORD-(q+b))))     /* Get 1 word contained byte */
# define MASK1(q,b) (b==BITS_PER_WORD ? MASK : (~(MASK<<b)<<(SWORD-(q+b))))     /* Mask of sword bits */


void gsbytes(p,u,q,b,s,n,gsbyte)   /* Common code for gbytes, sbytes */
ftn_int8 p[],u[];
ftn_int *q,*b,*s,*n;
void (*gsbyte)();
{       ftn_int jp,jq,ju;
        jp = 0;
        jq = *q;
        for (ju = 0; ju < *n; ++ju) {
                 (*gsbyte)(&p[jp],&u[ju],&jq,b);
                 jq += *b + *s;
                 jp += jq/SWORD;
                 jq %= SWORD;
        }
}


void gbytes(p,u,q,b,s,n)
ftn_int8 p[],u[];
ftn_int *q,*b,*s,*n;
{
        void gbyte();
        gsbytes(p,u,q,b,s,n,gbyte);
}


void gbyte(p,u,q,b)
ftn_int8 p[],*u;
ftn_int *q,*b;
{
        ftn_int qb,j,jq,jb;
        ftn_int8 lb;

        jq = *q;
        jb = *b;
        if (jq >= SWORD) {
                 j = jq/SWORD; /* number of words offset */
                 jq %= SWORD;  /* odd bits of offset     */
        }
        else {
                 j=0;
        }
        qb = jq + jb;
        if (qb > SWORD) {
                 qb = SWORD - jq;
                 jb -= qb;
                 lb = (G1BYTE(p[j],jq,qb)) << jb;
                 jq = 0;
                 j++;  /* increment to next word */
        }
        else lb = 0;
        *u = lb + (G1BYTE(p[j],jq,jb));
}

void sbytes(p,u,q,b,s,n)
ftn_int8 p[],u[];
ftn_int *q,*b,*s,*n;
{
        void sbyte();
        gsbytes(p,u,q,b,s,n,sbyte);
}

void sbyte(p,u,q,b)
ftn_int8 p[],*u;
ftn_int *q,*b;
{
        ftn_int qb,j,jq,jb;
        ftn_int8 rb;

        jq = *q;
        jb = *b;
        if (jq >= SWORD) {
                 j = jq / SWORD;    /* number of words offset */
                 jq %= SWORD;       /* odd bit offset         */
        }
        else {
                 j = 0;
        }
        qb = jq + jb;
        if (qb > SWORD) {
                 qb = SWORD - jq;
                 jq = SWORD - jb;
                 jb -= qb;
                 p[j] = ((p[j] >> qb) << qb) + (G1BYTE(*u,jq,qb));
                 jq = 0;
                 j++;  /* point to next word */
        }
        rb = G1BYTE(*u,SWORD-jb,jb);
        p[j] = (p[j] & ~MASK1(jq,jb)) + (rb << SWORD-(jb+jq));
}
