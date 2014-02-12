/* Library:port $Id: pbmesr.c 9378 2011-05-16 13:48:18Z xiaohua $

 * PBMESR -	Routine to get a single BUFR or GRIB message from
 *		file with unknown format.
 *		Doesn't work for COS blocked files.
 *
 * Author: Toon Moene, KNMI, 1995.
 *
 * On input, UNIT contains the Fortran unit number linked to the
 * file to be read, TYPE the message type (BUFR = 1, GRIB = 2),
 * BUFFER the address of the user buffer to fill and SIZE its extent.
 * On succesful execution, BUFFER is filled with the next message
 * from the file indicated by Fortran unit UNIT; SIZE is set to
 * the number of (32 or 64 bit) words transfered and ERROR is set to 0.
 *
 * Error conditions:
 *
 *	 1	End of File detected.
 *	 0	Successful completion.
 *	-1	Type is not BUFR (1) or GRIB (2).
 *	-2	File can not be 'stat'ed for size.
 *	-3	File can not be opened for reading.
 *	-4	Buffer of appropriate size can not be 'malloc'ed.
 *	-5	Reading of input file failed.
 *	-6	Too few bytes left in input for message.
 *	-7	Message larger than rest of input.
 *	-8	Message too large for user buffer.
 *	-9	File table full.
 */

#include <sys/types.h>
#include <sys/stat.h>
#include <stdlib.h>
#include <stdio.h>

/*
 * Define (un)signed word type (uword = unsigned word, sword = signed word).
 */

#ifdef INT64
typedef unsigned long long	uword;
typedef   signed long long	sword;
#else
typedef unsigned int		uword;
typedef   signed int		sword;
#endif

#define NFTAB	5

struct ftab	/* File table structure */
{
	sword		unit;		/* Unit number			*/
	unsigned char *	pbuf;		/* Address of internal buffer	*/
	size_t		psiz;		/* Size of internal buffer	*/
};

void
pbmesr_ (	sword	*unit,		/* I  Fortran unit number            */
		sword	*type,		/* I  BUFR or GRIB                   */
		uword	*buffer,	/* O  Address of buffer              */
		sword	*size,		/* IO Length of buffer               */
		sword	*error	)	/* O  Error return code              */
{
	static struct ftab ftable[NFTAB] =	{
		{0,NULL,0},
		{0,NULL,0},
		{0,NULL,0},
		{0,NULL,0},
		{0,NULL,0}		};
	static unsigned char	*p = NULL;
	unsigned char		*q;
	int			i, ixf, meslen, nwords;
	/*
	 * 1. Check value of type (1 = BUFR, 2 = GRIB)
	 */

	if (*type != 1 && *type != 2)
	{
		*error = -1;
		return;
	}
	/*
	 * 2. On first call, open the file and read its contents in buffer.
	 *    Use filename-of-unit-number-is-"fort.nn" convention.
	 *    Open the file.
	 *    Read all of the file in an malloc'd buffer.
	 *    Close the file.
	 */

	for (ixf = 0; ixf < NFTAB; ixf++)
		if (ftable[ixf].unit == *unit)
			break;

	if (ixf == NFTAB)	/* Unit not found - open new file */
	{
		FILE *fpin;
		char name[10];
		struct stat stbuf;

		for (ixf = 0; ixf < NFTAB; ixf++)
			if (ftable[ixf].unit == 0)
				break;

		if (ixf == NFTAB)	/* File table full; error */
		{
			*error = -9;
			return;
		}

		ftable[ixf].unit   = *unit;
		/* 2.1 Form file name. */

		sprintf(name, "fort.%d", (int) *unit);
		/* 2.2 Get size of file in bytes. */

		if (stat(name, &stbuf))
		{
			perror("can't stat input file");
			ftable[ixf].unit = 0;
			*error = -2;
			return;
		}

		ftable[ixf].psiz = stbuf.st_size;
		/* 2.3 Open the file for reading. */

		if ((fpin = fopen(name, "r")) == NULL)
		{
			perror("can't open input file");
			ftable[ixf].unit = 0;
			*error = -3;
			return;
		}
		/* 2.4 Round buffer size to read file into to
		       integral number of uwords.              */

		nwords = (ftable[ixf].psiz + sizeof(uword) - 1) / sizeof(uword);
		/* 2.5 Allocate the buffer to read the file into. */

		if ((ftable[ixf].pbuf =
			(unsigned char *) malloc(nwords * sizeof(uword)))
			== NULL)
		{
			perror("can't allocate file buffer");
			fclose(fpin);
			ftable[ixf].unit = 0;
			*error = -4;
			return;
		}

		p = ftable[ixf].pbuf;
		/* 2.6 Read all of the file into the buffer. */

		if (fread(ftable[ixf].pbuf, sizeof(unsigned char),
			ftable[ixf].psiz, fpin)
			!= ftable[ixf].psiz)
		{
			fprintf(stderr, "can't read input file\n");
			free(ftable[ixf].pbuf);
			fclose(fpin);
			ftable[ixf].unit = 0;
			*error = -5;
			return;
		}
		/* 2.7 Close the file. */

		fclose(fpin);
	}
          
	/* 3. Scan the buffer for the next BUFR / GRIB message. */

	for ( ; p - ftable[ixf].pbuf < ftable[ixf].psiz - 3; p++ )
	{
		int found;

		switch (*type)
		{
		case 1:	/* BUFR */
			found = (*(p+0) == 'B' && *(p+1) == 'U' &&
				 *(p+2) == 'F' && *(p+3) == 'R');
			break;
		case 2:	/* GRIB */
			found = (*(p+0) == 'G' && *(p+1) == 'R' &&
				 *(p+2) == 'I' && *(p+3) == 'B');
			break;
		}
		if (found)
			break;
	}
	/* 4. If we hit the end of the buffer, indicate End-of-File. */

	if (p - ftable[ixf].pbuf >= ftable[ixf].psiz - 3)
	{
		free(ftable[ixf].pbuf);
		ftable[ixf].unit = 0;
		*error = 1;
		return;
	}
	/* 5. Sanity check: number of bytes left must be more than 40,
	      (five empty sections). */

	if (p - ftable[ixf].pbuf > ftable[ixf].psiz - 40)
	{
		free(ftable[ixf].pbuf);
		ftable[ixf].unit = 0;
		*error = -6;
		return;
	}
	/* 6. Hack to get message length for Edition 0 GRIB messages
	      and Edition 0 and 1 BUFR messages (no total message
	      length in Section 0). */

	if (*(p+7) == 0 || *type == 1 && *(p+7) == 1)
	{
		int opt;
		/* 6.1 Edition 0 message. Point to length-of-Section 1 bytes. */

		q = p + 4;
		/* 6.2 A BUFR message can have an optional Section 2 ! */

		opt = 1;
		if (*type == 1)
		{
			opt = (*(q+7) >> 7) & 01;
		}
		/* 6.3 Add length of all Sections present. */

		for (i = 1; i <= 3 + opt; i++)
		{
			q += (*q << 16 | *(q+1) << 8 | *(q+2));
		}
		/* 6.4 Compute length of message. */

		meslen = q - p + 4;
	}
	else
	{
		/* 6.5 Edition 1 or higher.
                       Total message length is in Section 0. */

		meslen = (*(p+4) << 16 | *(p+5) << 8 | *(p+6));
	}
	/* 7. Count number of uwords to transfer. */

	nwords = (meslen + sizeof(uword) - 1) / sizeof(uword);
	/* 8. If message longer than remaining buffer space - error. */

	if (p - ftable[ixf].pbuf + meslen > ftable[ixf].psiz)
	{
		/* It might be a corrupted message. Don't close the stream.
		free(ftable[ixf].pbuf);
		ftable[ixf].unit = 0;					  */
		p += 4;		/* Enable further scan for next message.  */
		*error = -7;
		return;
	}
	/* 9. If the message doesn't fit into the user-supplied buffer -
              error. */

	if (nwords > *size)
	{
		/* Make this a continuable error. Don't close the stream.
		free(ftable[ixf].pbuf);
		ftable[ixf].unit = 0;					  */
		p += 4;		/* Enable further scan for next message.  */
		*error = -8;
		return;
	}
	/* 10. Copy the message to the user buffer, a uword at a time. */

	for ( i = 0, q = p; nwords > 0; nwords--, i++, q += sizeof(uword) )
	{
		uword accum = 0;
		int   j;

		for ( j = 0; j < sizeof(uword); j++ )
		{
			accum = (accum << 8 | *(q+j));
		}
		buffer[i] = accum;
	}
	p += meslen;
	/* 11. Set the number of words written and return success status. */

	*size  = i;
	*error = 0;
}
