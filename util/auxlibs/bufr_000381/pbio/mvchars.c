/**
* Copyright 1981-2007 ECMWF
* 
* Licensed under the GNU Lesser General Public License which
* incorporates the terms and conditions of version 3 of the GNU
* General Public License.
* See LICENSE and gpl-3.0.txt for details.
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "fortint.h"

fortint mvchars_(fortint * k, char * s, long ls) {
/*
// Callable from Fortran to move a string of characters from s to integer
// array k:
//
//       INTEGER K(*)
//       CHARACTER*(*) S
//       INTEGER MVCHARS
//       EXTERNAL MVCHARS
//
//       IRET = MVCHARS(K, S)
//
// Trailing blanks are ignored.
// IRET is the count of the number of characters moved.
*/
int loop, last = -1;
char * p = (char *) k;
/*
// Find the last non-blank character
*/
    for( loop = (ls - 1) ; loop >=0;  loop-- )
      if( *(s+loop) != ' ' ) {
        last = loop;
        break;
      }
/*
// Fill k from s
*/
    for( loop = 0; loop <= last ; loop++ )
      *p++ = *(s+loop);
  
    return (fortint) (last+1);
}

fortint mvchars(fortint * k, char * s, long ls) {

  return mvchars_(k,s,ls);
}
