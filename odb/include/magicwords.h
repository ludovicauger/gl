
/* magicwords.h */

#ifndef _MAGICWORDS_H_
#define _MAGICWORDS_H_

#define  PCMA 1346587969U /* 'PCMA' */
#define  ODB_ 1329873457U /* 'ODB1' */
#define  ODBI 1329873481U /* 'ODBI' */
#define  MR2D 1297232452U /* 'MR2D' */
#define  HC32 1212363570U /* 'HC32' */
#define  ALGN 1095518030U /* 'ALGN' */
#define  MMRY 1296912985U /* 'MMRY' */

#define  AMCP 1095582544U /* 'PCMA' , in reverse */
#define  _BDO  826426447U /* 'ODB1' , in reverse */
#define  IBDO 1229079631U /* 'ODBI' , in reverse */
#define  D2RM 1144148557U /* 'MR2D' , in reverse */
#define _23CH  842220360U /* 'HC32' , in reverse */
#define  NGLA 1313295425U /* 'ALGN' , in reverse */
#define  YRMM 1498565965U /* 'MMRY' , in reverse */

/* Access functions; also Fortran-callable */

extern void get_magic_pcma_(const int *reversed, unsigned int *value);
extern void get_magic_odb__(const int *reversed, unsigned int *value);
extern void get_magic_odbi_(const int *reversed, unsigned int *value);
extern void get_magic_mr2d_(const int *reversed, unsigned int *value);
extern void get_magic_hc32_(const int *reversed, unsigned int *value);
extern void get_magic_algn_(const int *reversed, unsigned int *value);
extern void get_magic_mmry_(const int *reversed, unsigned int *value);

/* Maximum # of columns permitted */

extern int ODB_maxcols();
extern void codb_maxcols_(int *maxcols);

#endif /* _MAGICWORDS_H_ */
