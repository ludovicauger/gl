/**** *lfi_util.c* - Ancillary routines
 *
 *    Author. 
 *    ------- 
 *     Philippe Marguinaud *METEO-FRANCE*
 *     Original : 12-08-2013
 *
 */
#include <stdlib.h>
#include <string.h>
#include "lfi_util.h"

/* Compute the length of a Fortran character string */
character_len lfi_fstrlen (const character * fstr, const character_len len)
{
  character_len i;
  for (i = len; i > 0; i--)
    if (fstr[i-1] != ' ')
      break;
  return i;
}

/* Makes a C character string out of a Fortran string */
char * lfi_fstrdup (const character * fstr, const character_len len)
{
  char * cstr;
  int i;
  cstr = (char *)malloc (len + 1);
  memcpy (cstr, fstr, len);
  cstr[len] = '\0';
  for (i = len-1; i >= 0; i--)
    if (fstr[i] == ' ')
      cstr[i] = '\0';
    else
      break;
  return cstr;
}

int lfi_fstrcmp (const character * s1, const character * s2, character_len len1, character_len len2)
{
  int i;
  len1 = lfi_fstrlen (s1, len1);
  len2 = lfi_fstrlen (s2, len2);
  if (len1 > len2)
    return +1;
  if (len1 < len2)
    return -1;
  for (i = 0; i < len1; i++)
    if (s1[i] > s2[i])
      return +1;
    if (s1[i] < s2[i])
      return -1;
  return 0;
}

char * lfi_dirname (const character * fstr, const character_len len)
{
  char * dir;
  int i;

  for (i = len; i > 0; i--)
    if (fstr[i-1] == '/')
      break;
 
  dir = (char *)malloc (i + 1);

  strncpy (dir, fstr, i);
  dir[i] = '\0';

  return strdup (dir);
}


