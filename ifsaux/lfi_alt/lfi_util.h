#ifndef _LFI_UTIL
#define _LFI_UTIL
/**** *lfi_util.h* 
 *
 *    Author. 
 *    ------- 
 *     Philippe Marguinaud *METEO-FRANCE*
 *     Original : 12-08-2013
 *
 */

#include "lfi_type.h"

extern character_len lfi_fstrlen (const character *, const character_len);
extern char * lfi_fstrdup (const character *, const character_len);
extern int lfi_fstrcmp (const character *, const character *, character_len, character_len);
extern char * lfi_dirname (const character *, const character_len);
extern int lfi_copy (const character *, const character *, character_len, character_len);
extern int lfi_mkdir (const char *);

#endif

