/* Some standard headers */
#include <stdlib.h>
#include <stdio.h>
#include <time.h>
#include <string.h>

/* Interface for the zlib library */
#include <zlib.h>

typedef double varfl;    /**< \brief Defines the internal float-variable type. 

                         Defines the internal float-variable type. 
                            This can
                            be float or double. Float needs less memory than
                            double. Double-floats need not to be converted by
                            your machine before operation (software runs 
                            faster). The default is double.
                            \note The format-string in all scanf-calls
                            must be changed for \p varfl-values !
                         */

unsigned char * my_compress(varfl * buf, int n, int * ncomp);
varfl * my_decompress(unsigned char * buf, unsigned long n, int * ndecomp);
