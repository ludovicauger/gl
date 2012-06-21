
/* privpub.h */

#ifndef _PRIVPUB_H_
#define _PRIVPUB_H_

#define PRIVATE static
#define PUBLIC

#if !defined(XPRIVATE)

#if defined(RS6K)
#define XPRIVATE PUBLIC
#else
#define XPRIVATE PRIVATE
#endif

#endif

/* Some common things ... */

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


#endif
