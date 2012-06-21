      SUBROUTINE EPOS(KFPCT,CDCONF,PCBUF1,KDIM,KLEN1,KIOFP)

      USE YOMDIM   , ONLY : NFPPHYB  ,NFPDYNB       
      USE YOMFPIOS , ONLY : NIOFPD   ,NBLIOFPD ,NIOBFFPD ,NPCKFFPD ,
     &             NEXPBFPD ,NIOFPP   ,NBLIOFPP ,NIOBFFPP ,NPCKFFPP ,
     &             NEXPBFPP ,LIOFPD   ,LIOFPP   ,NIOFPR   ,LIOFPR   ,
     &             NPCKFFPR ,NEXPBFPR
      USE PTRFPB2  , ONLY : NFPVT0
      USE YOMFPSC2 , ONLY : NFPROMAL
      USE YOMRFPDS , ONLY : NRFPOS        
      USE YOMFPEZO,  ONLY : GFPAUXBUF,NLENAUXFPBL,NSTAFPAUX       
      USE YOMPFPB  , ONLY : NSTAPFPB
      USE YOMRFPB  , ONLY : NSTARFPB
      USE YOMDFPB  , ONLY : NSTADFPB
      USE YOMFPSC2B, ONLY : NFPINT
      USE YOMPFPB  , ONLY : GPFPBUF  ,NLENPFPBL
      USE YOMDFPB  , ONLY : GDFPBUF  ,NLENDFPBL
      USE YOMRFPB  , ONLY : RFPBUF   ,NLENRFPBL

#ifdef DOC

!**** *EPOS*  - Control of EZONE computations (Full-POS)

!     PURPOSE.
!     --------

!      To extract the necessary fields and make fill the buffer 
!      which contains the fields to be biperiodicised.

!**   INTERFACE.
!     ----------
!       *CALL* *EPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!        KFPCT  : working packet number
!        CDCONF : 'P' for physical, 'D' for dynamical fields
!        PCBUF1 : C+I zone buffer of phys or dyn fields
!        KDIM   : max number of fields in BUF1
!        KLEN1  : buffer length
!        KIOFP  : I/O scheme unit number

!        IMPLICIT ARGUMENTS
!        --------------------
! See above USE

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!     Calls FPFILLB
!     Is called by FPEZO2M.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        G. Radnoti

!     MODIFICATIONS.
!     --------------
!        980909 ORIGINAL
!     ------------------------------------------------------------------
#endif
        
      REAL PCBUF1(KLEN1)
      REAL ZFP(NFPROMAL,KDIM)
      REAL ZFPAUX(NFPROMAL,NFPVT0)
      REAL ZRFP(NFPROMAL,NRFPOS)
      CHARACTER*1 CDCONF
      CHARACTER CLNAME*16(KDIM)

      INTERFACE
#include "sc2rdg.h"
      END INTERFACE

      IST =NFPINT(KFPCT,1)
      IEND=NFPINT(KFPCT,2)

!     1. READ THE CLIMATOLOGY
!        --------------------

      IF (NRFPOS.GT.0) THEN
        CALL SC2RDG(NFPROMAL,KFPCT,NRFPOS,NIOFPR,1,RFPBUF,NLENRFPBL,
     &   NSTARFPB(KFPCT),1,LIOFPR,IST,IEND,NPCKFFPR,NEXPBFPR,ZRFP)
      ENDIF

!     2. READ THE AUXILARY FIELDS FROM POST-PROCESSING
!        ---------------------------------------------

      IF (CDCONF.EQ.'P'.AND.NFPVT0.GT.0) THEN
        CALL SC2RDG(NFPROMAL,KFPCT,NFPVT0,IDUM,1,GFPAUXBUF,NLENAUXFPBL,
     &   NSTAFPAUX(KFPCT),1,.FALSE.,IST,IEND,NPCKFFPP,NEXPBFPP,ZFPAUX)
      ENDIF

!     3. READ THE FIELDS TO TREAT
!        ------------------------

      IF (CDCONF.EQ.'P') THEN 
        ISTAFPB=NSTAPFPB(KFPCT)
        CALL SC2RDG(NFPROMAL,KFPCT,NFPPHYB,NIOFPP,1,GPFPBUF,NLENPFPBL,
     &   NSTAPFPB(KFPCT),1,LIOFPP,IST,IEND,NPCKFFPP,NEXPBFPP,ZFP)
      ELSE
        ISTAFPB=NSTADFPB(KFPCT)
        CALL SC2RDG(NFPROMAL,KFPCT,NFPDYNB,NIOFPD,1,GDFPBUF,NLENDFPBL,
     &   NSTADFPB(KFPCT),1,LIOFPD,IST,IEND,NPCKFFPD,NEXPBFPD,ZFP) 
      ENDIF

!     4. FILL THE BIPERIODICISATION BUFFER
!        ---------------------------------

      CLNAME='????????????????'
      CALL FPFILLB(IST,IEND,NFPROMAL,KFPCT,ISTAFPB,ZFP,KDIM,ZRFP,
     & NSTAFPAUX(KFPCT),ZFPAUX,PCBUF1,KLEN1,CDCONF,KIOFP,CLNAME)

      RETURN
      END 
