#include <stdio.h>
#include <errno.h>
#include <string.h>

#if defined(__hppa)
int i_system(char *name, int length)
#else
int i_system_(char *name, int length)
#endif
{
	char string[256];
	int return_code = 0;

	strncpy(string, name, length);
	while(length && string[length-1] == ' ')length --;
	string[length]=0;

	return_code = system(string);
      if ( return_code != 0 ) {
		if ( errno != 0 ) 
			return_code = -errno;
		else
			return_code = -return_code;

	}

	return(return_code);
}


