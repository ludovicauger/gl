#include <unistd.h>
#include <sys/types.h>
#include <stdio.h>
 
 
typedef struct {
      int hi;
      int lo;
      } int8;
 
      void gsbite_mf_(int8 *ks,int8 *kd,int *kskst,int *ksize,
                   int *kskbtw,int *k,int *kbpw,int8 *kmask,char *yadir) {
 
/*--------------------------------------------------------------------------
     gsbite_mf: vectorising extraction/insertion of bits from/to bitstream
 
 input:
     ks:     if yadir='D', input bit stream, else output bit stream
     kd:     if yadir='D', output words, else input words
     kskst:  number of bits skipped at beginning of ks
     ksize:  number of bits to be extracted to one word of kd
     kskbtw: number of bits skipped between two words to be extracted
     k:      number of words to be extracted into kd (if .le.0, only
             calculate kbpw and kmask
     kbpw:   number of bits per word in ks, calculated if 0
     kmask:  masks for bit patterns, calculated if kmask(2).eq.0
     yadir:  direction of conversion: 'D' for decoding, i.e.
             extract words kd(1...k)  from bits ks(kskst+1....)
             if not 'D', encode, i.e. pack words kd(1....k) into bits
             ks(kskst+1.....kskst+k*(ksize+kskbtw))
 
 output:
     ks,kd:  see above
     kskst:  updated to nr of bits used, i.e. to kskst+k*(ksize+kskbtw)
     kbpw:   (if 0 on input): number of bits in each word of ks
     kmask:  (if (kmask(2) was 0 on input): bit pattern masks
 
                                                     FUJITSU 1996
--------------------------------------------------------------------------*/
 
      int8 is, imask, iwork;
      int j, i, ji, istep, iskws, ill, ibdl, istd, ilcf, ishf, ists;
      int ista, jbd, ienbs, iskw, iskb, ish, ibs, iend, ios, iod;
      uint pow2[32];
 
      kd--; ks--; kmask--;
 
      pow2[0] = 1;
      for (i=1;i<32;i++)
         pow2[i]=pow2[i-1]*2;
 
     /* 1. complete kbpw and kmask, return if 0 words are to be extracted */
 
     if (*kbpw == 0) {
        is.lo = ks[1].lo;
        is.hi = ks[1].hi;
        is=ks[1];
        ks[1].hi=0;
        ks[1].lo=1;
        while ((ks[1].hi != 0) || (ks[1].lo != 0)) {
           *kbpw=*kbpw+1;
           ks[1].hi = (ks[1].hi * 2) | (ks[1].lo / pow2[31]);
           ks[1].lo = (ks[1].lo * 2);
        }
        ks[1].lo = is.lo;
        ks[1].hi = is.hi;
     }
 
     if ((kmask[2].hi == 0) && (kmask[2].lo == 0)) {
        kmask[*kbpw+1].hi = 0;
        kmask[*kbpw+1].lo = 0;
        for (j=*kbpw;j>=1;j--) {
           if ((*kbpw-j) > 31) {
              kmask[j].hi = kmask[j+1].hi | pow2[*kbpw-j-32];
              kmask[j].lo = kmask[j+1].lo;
           } else {
              kmask[j].hi = kmask[j+1].hi;
              kmask[j].lo = kmask[j+1].lo | pow2[*kbpw-j];
           }
        }
     }
 
     if (*k < 0) return;
 
     /* 2. preset kd to 0 if kd is output i.e. when decoding */
 
     if (*yadir == 'D') {
        for (j=1;j<=*k;j++) {
           kd[j].hi = 0;
           kd[j].lo = 0;
        }
     }
 
 
     /* 3. calculate several parameters for looping (for efficiency, the
         code of sections 3.3 and 3.4 for k=1 is separated into 3.2)
 
        3.1 number of bits used per word, initial nr of skipped bits */
 
      istep=*ksize+(*kskbtw);
      iskws=*kskst;
 
     /* 3.2 vector loop length and step size in kd if k=1;ks step irrelvnt */
 
     if (*k == 1) {
        ill  = 1;
        ibdl = 2;
        istd = 1;
     } else {
 
     /* 3.3 step sizes in ks,kd: inverse of largest factor of istep,kbpw */
 
        ilcf=*kbpw;
        ishf=istep;
        while ((ilcf != ishf) && (ilcf != 1)) {
           if (ilcf > ishf)
              ilcf = ilcf - ishf;
           else
              ishf = ishf - ilcf;
        }
        istd=*kbpw/ilcf;
        ists=istep/ilcf;
 
     /* 3.4 vector loop length and switch-over point for smaller loop */
 
         ill=(*k-1)/istd+1;
         ibdl=*k-(ill-1)*istd;
     }
 
 
     /* 4. loop over first istd words of kd (trails the vector loop) */
 
      for (jbd=1;jbd<=istd;jbd++) {
 
     /* 4.1 last bit in ks to be treated */
 
      ienbs=iskws+(*ksize);
 
     /* 4.2 nr of words of ks to be skipped, nr of bits in those and this */
 
     iskw=iskws/(*kbpw);
     ista=iskw*(*kbpw);
     iskb=iskws-ista;
 
     /* 4.3 mask and left shift for the remaining bits */
 
     imask.lo=kmask[iskb+1].lo;
     imask.hi=kmask[iskb+1].hi;
     ish=(*ksize)+iskb;
 
     /* 4.4 position of current word of ks */
 
     ibs=iskw+1;
 
     /* 5.  loop over words of ks contributing to one word of kd */
 
continue500:
 
     /* 5.1 update shift and last bit in current word */
 
     ish=ish-(*kbpw);
     iend=ista+(*kbpw);
 
     /* 5.2 is last bit of current word outside range to be extracted */
 
     if (iend > ienbs) {
        ish=ienbs-iend;
        imask.hi=imask.hi & (~kmask[*kbpw+ish+1].hi);
        imask.lo=imask.lo & (~kmask[*kbpw+ish+1].lo);
     }
 
 
     /* 5.3 initial offsets for vector elements in vector loop */
 
     ios=0;
     iod=0;
 
     /* 6.  vector loop is over repeatedly occurring bitpatterns/masks */
 
      if(*yadir == 'D') {
      if (ish == 0)
#pragma loop novrec
         for (ji=1;ji<=ill;ji++) {
            kd[jbd+iod].hi=kd[jbd+iod].hi | (imask.hi & ks[ibs+ios].hi);
            kd[jbd+iod].lo=kd[jbd+iod].lo | (imask.lo & ks[ibs+ios].lo);
            iod=iod+istd;
            ios=ios+ists;
         };
      if ((ish > 0) && (ish < 32))
#pragma loop novrec
         for (ji=1;ji<=ill;ji++) {
            kd[jbd+iod].hi=kd[jbd+iod].hi
                          | (((imask.hi & ks[ibs+ios].hi)*pow2[ish])
                          | ((imask.lo & ks[ibs+ios].lo) / pow2[-ish+32]));
            kd[jbd+iod].lo=kd[jbd+iod].lo
                          | ((imask.lo & ks[ibs+ios].lo) * pow2[ish]);
            iod=iod+istd;
            ios=ios+ists;
         };
      if ((ish > 31) && (ish < 64))
#pragma loop novrec
         for (ji=1;ji<=ill;ji++) {
            kd[jbd+iod].hi=kd[jbd+iod].hi
                          | ((imask.lo & ks[ibs+ios].lo) * pow2[ish-32]);
            iod=iod+istd;
            ios=ios+ists;
         };
      if ((ish > -32) && (ish < 0))
#pragma loop novrec
         for (ji=1;ji<=ill;ji++) {
            kd[jbd+iod].hi=kd[jbd+iod].hi
                          | ((imask.hi & ks[ibs+ios].hi) / pow2[-ish]);
            kd[jbd+iod].lo=kd[jbd+iod].lo
                          | (((imask.lo & ks[ibs+ios].lo) / pow2[-ish])
                          | ((imask.hi & ks[ibs+ios].hi) * pow2[ish+32]));
            iod=iod+istd;
            ios=ios+ists;
         };
      if ((ish > -64) && (ish < -31))
#pragma loop novrec
         for (ji=1;ji<=ill;ji++) {
            kd[jbd+iod].lo=kd[jbd+iod].lo
                          | ((imask.hi & ks[ibs+ios].hi) / pow2[-ish-32]);
            iod=iod+istd;
            ios=ios+ists;
         };
      } else {
      if (ish ==0)
#pragma loop novrec
         for (ji=1;ji<=ill;ji++) {
            ks[ibs+ios].hi=(ks[ibs+ios].hi & (~imask.hi))
                          | (kd[jbd+iod].hi & imask.hi);
            ks[ibs+ios].lo=(ks[ibs+ios].lo & (~imask.lo))
                          | (kd[jbd+iod].lo & imask.lo);
            iod=iod+istd;
            ios=ios+ists;
         };
      if ((ish > -32) && (ish < 0))
#pragma loop novrec
         for (ji=1;ji<=ill;ji++) {
            ks[ibs+ios].hi=(ks[ibs+ios].hi & (~imask.hi))
                          | (((kd[jbd+iod].hi * pow2[-ish])
                          | kd[jbd+iod].lo / pow2[ish+32]) & imask.hi);
            ks[ibs+ios].lo=(ks[ibs+ios].lo & (~imask.lo))
                          | ((kd[jbd+iod].lo * pow2[-ish]) & imask.lo);
            iod=iod+istd;
            ios=ios+ists;
         };
      if ((ish > -64) && (ish < -31))
#pragma loop novrec
         for (ji=1;ji<=ill;ji++) {
            ks[ibs+ios].hi=(ks[ibs+ios].hi & (~imask.hi))
                          | ((kd[jbd+iod].lo * pow2[-ish-32]) & imask.hi);
            ks[ibs+ios].lo=(ks[ibs+ios].lo & (~imask.lo)) ;
            iod=iod+istd;
            ios=ios+ists;
         };
      if ((ish > 0) && (ish < 32))
#pragma loop novrec
         for (ji=1;ji<=ill;ji++) {
            ks[ibs+ios].hi=(ks[ibs+ios].hi & (~imask.hi))
                          | ((kd[jbd+iod].hi / pow2[ish]) & imask.hi);
            ks[ibs+ios].lo=(ks[ibs+ios].lo & (~imask.lo))
                          | (((kd[jbd+iod].lo / pow2[ish])
                          | (kd[jbd+iod].hi * pow2[-ish+32])) & imask.lo);
            iod=iod+istd;
            ios=ios+ists;
         };
      if ((ish > 31) && (ish < 64))
#pragma loop novrec
         for (ji=1;ji<=ill;ji++) {
            iwork.lo=kd[jbd+iod].hi / pow2[ish-32];
            ks[ibs+ios].hi=(ks[ibs+ios].hi & (~imask.hi));
            ks[ibs+ios].lo=(ks[ibs+ios].lo & (~imask.lo))
                          | ((kd[jbd+iod].hi / pow2[ish-32]) & imask.lo);
            iod=iod+istd;
            ios=ios+ists;
         };
      }
 
     /* 7.  end loops */
 
     /* 7.1 prepare for end of loop over words of ks witihn one kd word */
 
     ista=ista+(*kbpw);
 
     /* 7.2 next word of kd if extraction not completed */
 
     if(ista < ienbs) {
        imask.hi=kmask[1].hi;
        imask.lo=kmask[1].lo;
        ibs=ibs+1;
        goto continue500;
     }
 
     /* 7.8 prepare for end of loop over first words of kd */
 
      if(jbd == ibdl)ill=ill-1;
      iskws=iskws+istep;
 
     /* 7.9 end loop over first words of kd */
 
     }
 
     /* 8.  finished: update kskst and return */
 
     *kskst=*kskst+(*k)*istep;
 
}/* end */

