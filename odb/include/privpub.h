
/* privpub.h */

#ifndef _PRIVPUB_H_
#define _PRIVPUB_H_

#include <sys/types.h>

#define PRIVATE static
#define PUBLIC

/* Some common things ... */

#undef MIN
#define MIN(a,b) ( ((a) < (b)) ? (a) :  (b) )

#undef MAX
#define MAX(a,b) ( ((a) > (b)) ? (a) :  (b) )

#undef ABS
#define ABS(x)   ( ((x) >= 0)  ? (x) : -(x) )

#undef RNDUP
#define RNDUP(i,n) (( ( (i) + (n) - 1 ) / (n) ) * (n))

#ifdef RS6K
#define RAISE(sig) { xl__trbk_(); raise(sig); }
#else
#define RAISE raise
#endif

#ifndef O_LOCK_DONE
#define O_LOCK_DONE

/* OpenMP/ODB lock type */
/* Keep consistent with "ifsaux/include/drhook.h" */
/* Be ALSO consistent with OML_LOCK_KIND in ifsaux/module/yomoml.F90 */

typedef long long int o_lock_t; /* i.e. 64-bit integer */

extern void coml_init_lock_();
extern void coml_init_lockid_(o_lock_t *mylock);
extern void coml_set_lock_();
extern void coml_set_lockid_(o_lock_t *mylock);
extern void coml_unset_lock_();
extern void coml_unset_lockid_(o_lock_t *mylock);
extern void coml_test_lock_(int *is_set);
extern void coml_test_lockid_(int *is_set, o_lock_t *mylock);
extern void coml_in_parallel_(int *is_parallel_region);

#endif

typedef enum { false=0, true=1 } Bool;

/* char : Normally occupies 1 byte */

typedef unsigned int  boolean;

typedef boolean Boolean;

typedef unsigned char  byte;
typedef byte           byte1;
#if !defined(RS6K)
typedef unsigned char uchar;
#endif
typedef char            integer1;
typedef unsigned char  uinteger1;

/* short : Normally occupies 2 bytes */

typedef short           integer2;
#if !defined(RS6K) && !defined(LINUX) && !defined(HPPA) && !defined(VPP)
typedef unsigned short int ushort;
#endif
typedef unsigned short uinteger2;

/* int : Normally occupies 4 bytes */

/* typedef unsigned int uint; (defined via system include files) */
typedef int             integer4;
typedef unsigned int   uinteger4;

/* typedef unsigned long ulong; (defined via system include files) */

/* long long: A non-standard way to access 8 byte integer(s) */

typedef          long long int  longlong;
typedef          long long int  ll_t;
typedef unsigned long long int ulonglong;
typedef unsigned long long int u_ll_t;
typedef          long long int  integer8;
typedef unsigned long long int uinteger8;

/* float : 32-bit flp (normally IEEE-754), 4 bytes */

typedef float           real4;

/* double : 64-bit flp (normally IEEE-754), 8 bytes */

typedef double          real8;

/* Supported data types */
/* Moved here from odb.h on 7-Jan-2004/SS */

typedef int number;
typedef int pk1int;
typedef int pk2int;
typedef int pk3int;
typedef int pk4int;
typedef int pk5int;
typedef int pk9int;

typedef pk1int linkoffset_t; /* also follows packing#1 */
typedef pk1int linklen_t;    /* also follows packing#1 */

/* 
   typedef unsigned int Bitfield;
   typedef unsigned int hex4;

   We can't have (at least the above) unsigned ints since the following 
   substitution for unsigned int u and double d gets incorrect on RS6K,
   when d < 0 [... the IBM-s.o.b. RS6K sets the result to zero !!]

   u = d ;

   what appears to be working is, but very weird is:
   u = (int)d;

   but we don't want to use this cast-operator, since its introduction 
   would add even more confusion

   ==> lets make Bitfield and hex4 signed ints (29-May-2002/SS)

*/

typedef int Bitfield;
typedef int hex4;

typedef hex4 bufr;
typedef hex4 grib;

typedef integer4 integer;

/* These inherit corresponding packing method */

typedef pk1int yyyymmdd;
typedef pk1int hhmmss;

typedef double pk2real;
typedef double pk3real;
typedef double pk4real;
typedef double pk5real;
typedef double pk9real;
typedef pk3real string;
/* typedef double string; */

typedef double pk11real;
typedef double pk12real;
typedef double pk13real;
typedef double pk14real;
typedef double pk15real;
typedef double pk16real;
typedef double pk17real;
typedef double pk18real;
typedef double pk19real;

typedef double pk21real;
typedef double pk22real;
typedef double pk23real;
typedef double pk24real;
typedef double pk25real;
typedef double pk26real;
typedef double pk27real;
typedef double pk28real;
typedef double pk29real;

typedef real8 real;

/* S2D-business */

typedef union {
  double dval;
  uint ival[2];
  char str[9];
} S2D_Union;

typedef struct {
  uint ival[2];
} S2D_Type;

#define MASK_0           0U  /*                                 0 */
#define MASK_1           1U  /*                                 1 */
#define MASK_2           3U  /*                                11 */
#define MASK_3           7U  /*                               111 */
#define MASK_4          15U  /*                              1111 */
#define MASK_5          31U  /*                             11111 */
#define MASK_6          63U  /*                            111111 */
#define MASK_7         127U  /*                           1111111 */
#define MASK_8         255U  /*                          11111111 */
#define MASK_9         511U  /*                         111111111 */
#define MASK_10       1023U  /*                        1111111111 */
#define MASK_11       2047U  /*                       11111111111 */
#define MASK_12       4095U  /*                      111111111111 */
#define MASK_13       8191U  /*                     1111111111111 */
#define MASK_14      16383U  /*                    11111111111111 */
#define MASK_15      32767U  /*                   111111111111111 */
#define MASK_16      65535U  /*                  1111111111111111 */
#define MASK_17     131071U  /*                 11111111111111111 */
#define MASK_18     262143U  /*                111111111111111111 */
#define MASK_19     524287U  /*               1111111111111111111 */
#define MASK_20    1048575U  /*              11111111111111111111 */
#define MASK_21    2097151U  /*             111111111111111111111 */
#define MASK_22    4194303U  /*            1111111111111111111111 */
#define MASK_23    8388607U  /*           11111111111111111111111 */
#define MASK_24   16777215U  /*          111111111111111111111111 */
#define MASK_25   33554431U  /*         1111111111111111111111111 */
#define MASK_26   67108863U  /*        11111111111111111111111111 */
#define MASK_27  134217727U  /*       111111111111111111111111111 */
#define MASK_28  268435455U  /*      1111111111111111111111111111 */
#define MASK_29  536870911U  /*     11111111111111111111111111111 */
#define MASK_30 1073741823U  /*    111111111111111111111111111111 */
#define MASK_31 2147483647U  /*   1111111111111111111111111111111 */
#define MASK_32 4294967295U  /*  11111111111111111111111111111111 */

#define MASK(n) MASK_##n

#define IOR(x,y)   ((x) | (y))
#define IAND(x,y)  ((x) & (y))

#define ISHFTL(x,n) ((x) << (n))
#define ISHFTR(x,n) ((x) >> (n))

#define GET_BITS(x, pos, len)      IAND(ISHFTR((int)(x), pos), MASK(len))

#define PUT_BITS(to, x, pos, len) \
  to = IOR(IAND(to, ~(ISHFTL(MASK(len), pos))), \
           IAND((int)(x), ISHFTL(MASK(len), pos)))

#define BYTESIZE(x) (x##len * sizeof(*x))
#define BYTESIZE2(x,elemsize) (x##len * (elemsize))

typedef struct {
#ifdef LITTLE
  unsigned int pmethod:8; /* Value 0 .. 255 ; 
			     0 means not packed;
			     1,2,3,5,9,11-19,21-29 methods implemented
			     255 means not really packed, but PCMA-header exists for MDI's */

  unsigned int signbit:1;  /* signed = 1, unsigned = 0 */

  unsigned int byte_swappable:1; /* byte swapping applicable = 1, N/A i.e. raw data = 0 */

  unsigned int precision_bits:6; /* power of 2 for length of data; range = [0..63] bits */

  unsigned int base_type:2; /* other = 0, int = 1, flp = 2, complex flp = 3 
			       notes: 
			       - if other, look for other_type
			       - precion_bits used for length as 2^precision_bits
			       - if int, check also signed/unsigned part
			    */
  
  unsigned int other_type:14; /* used when base_type == 0 ; currently defined
				 undefined   = 00 000 000 000 000 =     0 = 0x0
				 Bitfield    = 00 000 000 000 001 =     1 = 0x1
				 (note: also precision_bits must be 5 i.e. 2^5 == 32; 
				 preferably unsigned)
				 string      = 00 000 000 000 010 =     2 = 0x2 
				 (note: alias to char(8); 
				 also precision_bits should be 3 i.e. 2^3 == 8 bytes;
				 byte_swappable must be == 0 i.e. raw)
				 yyyymmdd    = 00 000 000 000 100 =     4 = 0x4
				 (note: preferably unsigned)
				 hhmmss      = 00 000 000 001 000 =     8 = 0x8
				 (note: preferably unsigned)
				 linkoffset_t = 00 000 000 010 000 =    16 = 0x10
				 (note: preferably unsigned)
				 linklen_t    = 00 000 000 100 000 =    32 = 0x20
				 (note: preferably unsigned)
				 bufr-data   = 00 000 001 000 000 =    64 = 0x40
				 (note: also byte_swappable must be == 0 i.e. raw;
				 also precision_bits must be 5 i.e. 2^5 == 32)
				 grib-data   = 00 000 010 000 000 =   128 = 0x80
				 (note: also byte_swappable must be == 0 i.e. raw;
				 also precision_bits must be 5 i.e. 2^5 == 32)
				 blob        = 00 000 100 000 000 =   256 = 0x100
				 (note: precision_bits used for length; up to 2^16 bytes; enough ?;
				 byte_swappable must be == 0 i.e. raw)
				 long blob   = 00 001 000 000 000 =  512 = 0x200
				 (note: precision_bits used for length; up to 2^31 bytes; enough ?;
				 byte_swappable must be == 0 i.e. raw)
				 char        = 00 010 000 000 000 =  1024 = 0x400
				 (note: precision_bits used for length;
				 byte_swappable must be == 0 i.e. raw)
				 varchar     = 00 100 000 000 000 =  2048 = 0x800
				 (note: precision_bits used for maximum length;
				 byte_swappable must be == 0 i.e. raw)
				 reserved_1  = 01 000 000 000 000 =  4096 = 0x1000
				 reserved_2  = 10 000 000 000 000 =  8192 = 0x2000
			      */ 
#else /* Big endian */
  unsigned int other_type:14;
  unsigned int base_type:2;
  unsigned int precision_bits:6;
  unsigned int byte_swappable:1;
  unsigned int signbit:1;
  unsigned int pmethod:8;
#endif
} odb_types_t;

PUBLIC uint get_dtnum(const char *dt);
PUBLIC  int get_dtsize(const char *dt);

#define EXTRACT_PMETHOD(x)   GET_BITS(x,0,8)
#define EXTRACT_DATATYPE(x)  GET_BITS(x,8,24)
#define EXTRACT_SIGNBIT(x)   GET_BITS(x,8,1)
#define EXTRACT_SWAPPABLE(x) GET_BITS(x,9,1)
#define EXTRACT_PRECISION(x) GET_BITS(x,10,6)
#define EXTRACT_BASETYPE(x)  GET_BITS(x,16,2)
#define EXTRACT_OTHERTYPE(x) GET_BITS(x,18,14)

/* The following is a product of ../tools/typebits.c -program output */

/* signbit=0, byte_swappable=0, precision_bits=0, base_type=0, other_type=0x0 (0) */
#define DATATYPE_UNDEF                0x0          /* (0 dec) undef */

/* signbit=0, byte_swappable=0, precision_bits=0, base_type=1, other_type=0x0 (0) */
#define DATATYPE_BIT                  0x100        /* (256 dec) bit : 1 bits, 0 bytes */

/* signbit=1, byte_swappable=1, precision_bits=3, base_type=1, other_type=0x0 (0) */
#define DATATYPE_INT1                 0x10f        /* (271 dec) char : 8 bits, 1 bytes */

/* signbit=1, byte_swappable=1, precision_bits=4, base_type=1, other_type=0x0 (0) */
#define DATATYPE_INT2                 0x113        /* (275 dec) short : 16 bits, 2 bytes */

/* signbit=1, byte_swappable=1, precision_bits=5, base_type=1, other_type=0x0 (0) */
#define DATATYPE_INT4                 0x117        /* (279 dec) int : 32 bits, 4 bytes */

/* signbit=1, byte_swappable=1, precision_bits=6, base_type=1, other_type=0x0 (0) */
#define DATATYPE_INT8                 0x11b        /* (283 dec) long long : 64 bits, 8 bytes */

/* signbit=0, byte_swappable=1, precision_bits=3, base_type=1, other_type=0x0 (0) */
#define DATATYPE_UINT1                0x10e        /* (270 dec) uchar : 8 bits, 1 bytes */

/* signbit=0, byte_swappable=1, precision_bits=4, base_type=1, other_type=0x0 (0) */
#define DATATYPE_UINT2                0x112        /* (274 dec) ushort : 16 bits, 2 bytes */

/* signbit=0, byte_swappable=1, precision_bits=5, base_type=1, other_type=0x0 (0) */
#define DATATYPE_UINT4                0x116        /* (278 dec) uint : 32 bits, 4 bytes */

/* signbit=0, byte_swappable=1, precision_bits=6, base_type=1, other_type=0x0 (0) */
#define DATATYPE_UINT8                0x11a        /* (282 dec) ulonglong : 64 bits, 8 bytes */

/* signbit=0, byte_swappable=1, precision_bits=5, base_type=2, other_type=0x0 (0) */
#define DATATYPE_REAL4                0x216        /* (534 dec) float : 32 bits, 4 bytes */

/* signbit=0, byte_swappable=1, precision_bits=6, base_type=2, other_type=0x0 (0) */
#define DATATYPE_REAL8                0x21a        /* (538 dec) double : 64 bits, 8 bytes */

/* signbit=0, byte_swappable=1, precision_bits=7, base_type=2, other_type=0x0 (0) */
#define DATATYPE_REAL16               0x21e        /* (542 dec) long double : 128 bits, 16 bytes */

/* signbit=0, byte_swappable=1, precision_bits=6, base_type=3, other_type=0x0 (0) */
#define DATATYPE_CMPLX4               0x31a        /* (794 dec) complex4 : 64 bits, 8 bytes */

/* signbit=0, byte_swappable=1, precision_bits=7, base_type=3, other_type=0x0 (0) */
#define DATATYPE_CMPLX8               0x31e        /* (798 dec) complex8 : 128 bits, 16 bytes */

/* signbit=0, byte_swappable=1, precision_bits=8, base_type=3, other_type=0x0 (0) */
#define DATATYPE_CMPLX16              0x322        /* (802 dec) complex16 : 256 bits, 32 bytes */

/* signbit=0, byte_swappable=1, precision_bits=5, base_type=0, other_type=0x1 (1) */
#define DATATYPE_BITFIELD             0x416        /* (1046 dec) Bitfield : 32 bits, 4 bytes */

/* signbit=0, byte_swappable=0, precision_bits=6, base_type=0, other_type=0x2 (2) */
#define DATATYPE_STRING               0x818        /* (2072 dec) string : 64 bits, 8 bytes */

/* signbit=0, byte_swappable=1, precision_bits=5, base_type=0, other_type=0x4 (4) */
#define DATATYPE_YYYYMMDD             0x1016       /* (4118 dec) yyyymmdd : 32 bits, 4 bytes */

/* signbit=0, byte_swappable=1, precision_bits=5, base_type=0, other_type=0x8 (8) */
#define DATATYPE_HHMMSS               0x2016       /* (8214 dec) hhmmss : 32 bits, 4 bytes */

/* signbit=1, byte_swappable=1, precision_bits=5, base_type=0, other_type=0x10 (16) */
#define DATATYPE_LINKOFFSET           0x4017       /* (16407 dec) linkoffset_t : 32 bits, 4 bytes */

/* signbit=1, byte_swappable=1, precision_bits=5, base_type=0, other_type=0x20 (32) */
#define DATATYPE_LINKLEN              0x8017       /* (32791 dec) linklen_t : 32 bits, 4 bytes */

/* signbit=0, byte_swappable=1, precision_bits=5, base_type=0, other_type=0x40 (64) */
#define DATATYPE_BUFR                 0x10016      /* (65558 dec) bufr : 32 bits, 4 bytes */

/* signbit=0, byte_swappable=1, precision_bits=5, base_type=0, other_type=0x80 (128) */
#define DATATYPE_GRIB                 0x20016      /* (131094 dec) grib : 32 bits, 4 bytes */

/* signbit=0, byte_swappable=0, precision_bits=19, base_type=0, other_type=0x100 (256) */
#define DATATYPE_BLOB                 0x4004c      /* (262220 dec) blob64kB : 65536 bytes */

/* signbit=0, byte_swappable=0, precision_bits=34, base_type=0, other_type=0x200 (512) */
#define DATATYPE_LONGBLOB             0x80088      /* (524424 dec) blob2GB : 2147483648 bytes */

/* signbit=0, byte_swappable=0, precision_bits=11, base_type=0, other_type=0x400 (1024) */
#define DATATYPE_CHAR                 0x10002c     /* (1048620 dec) char(1:255) : 256 bytes */

/* signbit=0, byte_swappable=0, precision_bits=11, base_type=0, other_type=0x800 (2048) */
#define DATATYPE_VARCHAR              0x20002c     /* (2097196 dec) varchar(1:255) : 256 bytes */

#endif
