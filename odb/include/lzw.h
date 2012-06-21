#ifndef _LZW_H_
#define _LZW_H_

/**************************************************************************
.TITLE    ECMWF Utility
.NAME     LZW
.SECTION  L
.AUTHOR   A lot, polishing done by Baudouin Raoult
.ORIGIN   pbmtogif, compress, mars
.LANGUAGE ANSI-C
.DATE     03-NOV-1995 / 16-OCT-1995 / OP
.VERSION  3.3
*         Added without modifications from ECMWF mars
************************************o*************************************/

/* #include <Memory.h> */
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*
#if defined(CRAY) || defined(VPP) || defined(SGI)
#include <string.h>
#else
#include <bstring.h>
#endif
*/

#define MAXCODE(n)	((1 << (n)) - 1)
#define CHECK_GAP	10000		/* enc_ratio check interval */

#define	BITS_MIN	9		/* start with 9 bits */
#define	BITS_MAX	12		/* max of 12 bit strings */
#define	CODE_CLEAR	256		/* code to clear string table */
#define	CODE_EOI	257		/* end-of-information code */
#define CODE_FIRST	258		/* first free code entry */
#define	CODE_MAX	MAXCODE(BITS_MAX)
#if 1
#define	HSIZE		9001		/* 91% occupancy */
#define	HSHIFT		(8-(16-13))
#else
#define	HSIZE		5003		/* 80% occupancy */
#define	HSHIFT		(8-(16-12))
#endif

#define lzw_encode lzw_pack
#define lzw_decode lzw_unpack

typedef int           John;
typedef unsigned int uJohn;

static John	         incount;
static John	         outcount;
static John          bitio_used   = 0;
static uJohn bitio_buffer = 0;

/*====================================================================*/

static John     errflg;
static John     outlen;
static unsigned char *outbuffer;

#define OUT(x) do {\
		unsigned char _c = x; \
		if(++outcount>outlen) errflg++; else *outbuffer++ = _c;\
	}while(0)

/*====================================================================*/

static void write_code(uJohn code,John nbits)
{

	if(nbits + bitio_used > sizeof(bitio_buffer)*8L)
	{
		while(bitio_used >= 8L)
		{
			unsigned char c =  (bitio_buffer >> (8L*sizeof(bitio_buffer) - 8L));
			OUT(c);
			bitio_buffer <<= 8L;
			bitio_used    -= 8L;
		}
	}

	code <<= (sizeof(code)*8L- nbits - bitio_used);
	bitio_buffer += code;
	bitio_used   += nbits;
}

static void flush_code(void)
{
	while(bitio_used > 0)
	{
		unsigned char c =  (bitio_buffer >> (8L*sizeof(bitio_buffer) - 8L));
		OUT(c);
		bitio_buffer <<= 8L;
		bitio_used    -= 8L;
	}
}

static void init_table(register int *table,register int size)
{
	while(size--) *table++ = -1;
}


static unsigned char masks[] =  {
	0x00, 0x01, 0x03, 0x07, 0x0F, 0x1F, 0x3F, 0x7F, 0xFF,
};

static uJohn read_code(unsigned char *p,John *bitp,John nbits)
{
	John            len    = nbits;
	John            skip   = *bitp;
	int             s = skip%8;
	int             n = 8-s;
	uJohn   ret=0;

	p += (skip >> 3); /* skip the bytes */

	if(s) {
		ret = masks[n] & *p++;
		len -= n;
	}

	while(len >= 8)
	{
		ret = (ret<<8) + *p++;
		len -= 8;
	}
	ret = (ret << len) + (*p >> (8-len));

	*bitp += nbits;

	return ret;
}



John lzw_decode(unsigned char *ibuf, John ilen,
unsigned char *obuf, John olen)
{
	short         prefix[HSIZE];
	unsigned char suffix[CODE_MAX+1];
	unsigned char stack [HSIZE];

	unsigned char *stackp = stack;
	John code,firstchar, oldcode, incode;
	int i;
	John bitp = 0;
	int maxcode;
	John  first_free;
	John  nbits;

	for(i=0;i<256;i++)
		suffix[i] = (unsigned char)i;

	/* Initialize globals */

	errflg       = 0;
	outbuffer    = obuf;
	outlen       = olen;
	bitio_used   = 0;
	bitio_buffer = 0;
	outcount     = 0;
	incount      = 0;

	maxcode    = MAXCODE(BITS_MIN) - 1;
	nbits      = BITS_MIN;
	first_free = CODE_FIRST;

	while((code = read_code(ibuf,&bitp,nbits)) != CODE_EOI)
	{
		if(code == CODE_CLEAR)
		{
			bzero(prefix, sizeof(prefix));

			nbits      = BITS_MIN;
			maxcode    = MAXCODE(BITS_MIN) - 1;
			first_free = CODE_FIRST;

			if((code = read_code(ibuf,&bitp,nbits)) == CODE_EOI)
				break;

			OUT(code);

			oldcode = firstchar = code;
			continue;

		}
		incode = code;

		if (code >= first_free) /* code not in table */
		{
			*stackp++ = firstchar;
			code = oldcode;
		}

		while(code >= 256)
		{
			*stackp++ = suffix[code];
			code      = prefix[code];
		}

		*stackp++ = firstchar = suffix[code];

		do {
			OUT(*--stackp);
		} while (stackp > stack);


		if ((code = first_free) < CODE_MAX) {

			prefix[code] = oldcode;
			suffix[code] = firstchar;
			first_free++;

			if (first_free > maxcode) {
				nbits++;
				if (nbits > BITS_MAX) nbits = BITS_MAX;
				maxcode = MAXCODE(nbits) - 1;
			}
		}
		oldcode = incode;


	}

	return errflg?-outcount:outcount;
}

#define NEXTBYTE(c,buf) c = *buf++

John lzw_encode(unsigned char *ibuf, John ilen,
unsigned char *obuf, John olen)
{
	John string;
	int h,disp,ent;
	/* int l; */
	int maxcode;
	John  first_free;
	John  nbits;

	int	    stringtab[HSIZE];
	short 	codetab[HSIZE];

	/* Initialize globals */

	errflg       = 0;
	outbuffer    = obuf;
	outlen       = olen;
	bitio_used   = 0;
	bitio_buffer = 0;
	outcount     = 0;
	incount      = 0;



	nbits      = BITS_MIN;

	init_table(stringtab,HSIZE);
	first_free = CODE_FIRST;

	maxcode =  MAXCODE(BITS_MIN);

	write_code(CODE_CLEAR,nbits);


	NEXTBYTE(ent,ibuf);

	ilen--;
	incount++;

	while(ilen--)
	{
		int c;

		NEXTBYTE(c,ibuf);

		incount++;
		string = ((John)c << BITS_MAX) + ent;
		h = (c << HSHIFT) ^ ent;	/* xor hashing */

		/* while(h<0) h+=HSIZE; h %= HSIZE; */

		if (stringtab[h] == string) {
			ent = codetab[h];
			continue;
		}
		if (stringtab[h] >= 0) {
			/*
			 * Primary hash failed, check secondary hash.
			 */
			disp = HSIZE - h;
			if (h == 0)
				disp = 1;
			do {
				if ((h -= disp) < 0)
					h += HSIZE;
				if (stringtab[h] == string) {
					ent = codetab[h];
					goto hit;
				}
			} while (stringtab[h] >= 0);
		}
		/*
		 * New entry, emit code and add to table.
		 */

		write_code(ent,nbits);

		ent          = c;
		codetab[h]   = first_free++;
		stringtab[h] = string;

		if (first_free == CODE_MAX - 1) {
			/* table is full, emit clear code and reset */

			/* ratio = 0; */
			init_table(stringtab,HSIZE);
			first_free = CODE_FIRST;
			write_code(CODE_CLEAR,nbits);
			nbits   = BITS_MIN;
			maxcode =  MAXCODE(BITS_MIN);

		} else {

			/*
			 * If the next entry is going to be too big for
			 * the code size, then increase it, if possible.
			 */

			if (first_free > maxcode) {
				nbits++;
				/* assert(nbits <= BITS_MAX); */
				maxcode =  MAXCODE(nbits);
			}
#if 0
			else if(incount >= checkpoint) {
				float rat = incount/outcount;
				printf("%d/%d = %d%%\n",
				    outcount,incount,
				    (100*outcount)/incount);
				checkpoint += CHECK_GAP;

				if(rat < ratio)
				{
					write_code(CODE_CLEAR);
					init_table(stringtab,HSIZE);
					first_free = CODE_FIRST;
					nbits      = BITS_MIN;
					maxcode    =  MAXCODE(BITS_MIN);
					ratio = 0;
				}
				else ratio = rat;
			}
#endif
		}

hit:
		;
	}

	write_code(ent,nbits);
	write_code(CODE_EOI,nbits);
	flush_code();

	return errflg?-outcount:outcount;

}

#endif
