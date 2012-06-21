#include "bufrio.h"

/* bufr_special.c: Extracts some data from BUFR editions >= 2 */

#define BUFR 1112884818U /* 'BUFR' */

#define oct4(p) (256U * (256U * (256U * (*(p)) + (*(p+1))) + (*(p+2))) + (*(p+3)))
#define oct3(p)         (256U * (256U * (*(p)) + (*(p+1))) + (*(p+2)))
#define oct2(p)                 (256U * (*(p)) + (*(p+1)))

static int
get_numsubsets(const byte1 msg[])
{
  int n = 0;
  int lensec1, lensec2;
  const byte1 *p;

  p = &msg[7+1];
  lensec1 = oct3(p);

  if (msg[15] & 0x80) {
    p = &msg[7+lensec1+1];
    lensec2 = oct3(p);
  }
  else {
    lensec2 = 0;
  }
    
  p = &msg[7+lensec1+lensec2+5];

  n = oct2(p);

  return n;
}

void
Bufr_msg_scan_1(IObuf *bufrdata, 
		int   *nummsg, 
		int   *maxmsglen)
{
  const byte1 *p = bufrdata->p;
  int len  = bufrdata->len;
  int j, inc = 1;
  unsigned int tmp;
  int Nummsg = 0;
  int Maxmsglen = 0;

  for (j=0; j<len; j+=inc) {
    inc = 1;

    if (*p == 'B') {
      tmp = oct4(p);
      if (tmp == BUFR) {
	Nummsg++;
	inc = oct3(p+4);
	Maxmsglen = MAX(Maxmsglen, inc);
      }
    }

    p += inc;
  }

  *nummsg = Nummsg;
  *maxmsglen = Maxmsglen;
}


void
Bufr_msg_scan_2(IObuf    *bufrdata,
		int       nummsg,
		int       msglen[],
		int       msgoffset[],
		int       msgsubsets[])
{
  const byte1 *p = bufrdata->p;
  int len  = bufrdata->len;
  int j, inc = 1;
  int msgno = 0;
  unsigned int tmp;

  for (j=0; j<len; j+=inc) {
    inc = 1;

    if (*p == 'B') {
      tmp = oct4(p);
      if (tmp == BUFR) {
	inc = oct3(p+4);
	msglen[msgno] = inc;
	msgoffset[msgno] = j;
	msgsubsets[msgno] = get_numsubsets(p);
	msgno++;
      }
    }

    p += inc;
  }
}

int 
Bufr_memread(const integer4 *unit, 
	     IObufr         *pbufrio, 
	     integer4        pbuf[], 
	     int             bufsize,
	     integer4       *nummsg_read)
{
  /* Puts as many messages as possible into the pbuf[] */

  int rc = 0;
  int nextmsg;
  int Nummsg_read = 0;
  integer4 *p = pbuf;

  nextmsg = pbufrio->nextmsg;

  while (nextmsg < pbufrio->global.nummsg) {
    int offset = pbufrio->msgoffset[nextmsg];
    int lenmsg = pbufrio->msglen[nextmsg];
    int lenint = RNDUP(lenmsg, sizeof(integer4))/sizeof(integer4);
    byte1 *msg = &pbufrio->bufrdata.p[offset];
    
    if (lenint > bufsize) {
      /* Cannot fit more data into the pbuf[] */
      rc = p - pbuf;
      break;
    }

    /* Zero the last integer word first */
    p[lenint-1] = 0;

    /* Copy BUFR-message to pbuf[] */
    memcpy(p, msg, lenmsg);

    bufsize -= lenint;
    p += lenint;
    Nummsg_read++;

    nextmsg++;
  }

  pbufrio->nextmsg += Nummsg_read;

 finish:

  *nummsg_read = Nummsg_read;

  return rc;
}

int
Bufr_gather_info(const integer4 *unit, IObufr *pbufrio)
{
  int rc = 0;

  if (pbufrio->io.is_inuse &&
      pbufrio->io.read_only &&
      !pbufrio->jinfo) {

    /* Read bin(s) in-core and form an info-table */
    integer4 *info = NULL;
    integer4 infolen = 0;
    integer4 retc;
    bufr_info_(unit, info, &infolen, &retc);
    
    if (retc != 0) {
      /* Some error */
      rc = -abs(retc);
    }
  }

  return rc;
}
