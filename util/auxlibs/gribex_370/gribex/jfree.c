/**
* Copyright 1981-2007 ECMWF
* 
* Licensed under the GNU Lesser General Public License which
* incorporates the terms and conditions of version 3 of the GNU
* General Public License.
* See LICENSE and gpl-3.0.txt for details.
*/

#include <stdlib.h>

void jfree( int ** n)
{
    free(*n);
}

void jfree_( int ** n)
{
    free(*n);
}
