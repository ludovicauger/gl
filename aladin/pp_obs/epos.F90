SUBROUTINE EPOS(KFPCT,CDCONF,PCBUF1,KLEN1,KIO,KPCK,KEXP,LDIO,KSTABUF)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFPPHYB  ,NFPDYNB
USE YOMFPIOS , ONLY : LIOFPD   ,NIOFPD   ,NPCKFFPD ,NEXPBFPD &
                     &,LIOFPP   ,NIOFPP   ,NPCKFFPP ,NEXPBFPP &
                     &,LIOFPR   ,NIOFPR   ,NPCKFFPR ,NEXPBFPR
USE YOMFPIOE , ONLY : LIOFP2   ,NIOFP2   ,NPCKFFP2 ,NEXPBFP2
USE PTRFPB2  , ONLY : NFPVT0
USE YOMFPSC2 , ONLY : NFPROMAL
USE YOMRFPDS , ONLY : NRFPOS
USE YOMFPSC2B, ONLY : NFPINT
USE YOMPFPB  , ONLY : GPFPBUF  ,NLENPFPBL  ,NSTAPFPB
USE YOMDFPB  , ONLY : GDFPBUF  ,NLENDFPBL  ,NSTADFPB
USE YOMRFPB  , ONLY : RFPBUF   ,NLENRFPBL  ,NSTARFPB
USE YOMFPEZO,  ONLY : GFPAUXBUF,NLENAUXFPBL,NSTAFPAUX

#ifdef DOC

!**** *EPOS*  - Prepare to fill biperiodicisation buffer (Aladin-Fullpos)

!     PURPOSE.
!     --------

!      To extract the necessary fields to fill the buffer
!      which contains the fields to be biperiodicised.

!**   INTERFACE.
!     ----------
!       *CALL* *EPOS(KFPCT,CDCONF,PCBUF1,KLEN1,KIO,KPCK,KEXP,LDIO,KSTABUF)*

!        EXPLICIT ARGUMENTS
!        ------------------
!        KFPCT  : working packet number
!        CDCONF : 'I' for physical, else dynamical fields
!        PCBUF1 : biperiodicisation buffer of phys or dyn fields
!        KLEN1  : biperiodicisation buffer length
!        KIO  : workfile unit number if I/O scheme on biperiodicisation data
!        KPCK   : packing factor for biperiodicisation data
!        KEXP   : number of bits for exponent when packing biperiodicisation data
!        LDIO   : .TRUE. if I/O scheme on biperiodicisation data
!        KSTABUF: start adress of the current packet in biperiodicisation buffer

!        IMPLICIT ARGUMENTS
!        ------------------
!          See above USE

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
!        R. El Khatib : 99-02-18 interface
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE
LOGICAL,   INTENT(IN)  :: LDIO
INTEGER_M,   INTENT(IN)  :: KLEN1, KFPCT, KPCK, KEXP, KIO, KSTABUF
CHARACTER, INTENT(IN)  :: CDCONF*1
REAL_B,      INTENT(OUT) :: PCBUF1(KLEN1)

!     ZAUX   : row of auxilary fields
!     ZRFP   : row of climatological fields
!     ZROW   : row of post-processed fields
!     CLNAME : array of fields names (useless here)
!     CLCONF : configuration of work for FPFILLB

REAL_B :: ZAUX(NFPROMAL,NFPVT0)
REAL_B :: ZRFP(NFPROMAL,NRFPOS)
REAL_B, ALLOCATABLE :: ZROW(:,:)
CHARACTER*1 CLCONF
CHARACTER*16, ALLOCATABLE :: CLNAME(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IFLDROW, IST, ISTAFPB


INTERFACE
#include "sc2rdg.h"
END INTERFACE
!     ------------------------------------------------------------------

!     0. PREPARATIONS
!        ------------

IST =NFPINT(KFPCT,1)
IEND=NFPINT(KFPCT,2)

!     1. READ THE CLIMATOLOGY
!        --------------------

IF (NRFPOS > 0) THEN
  CALL SC2RDG(NFPROMAL,KFPCT,NRFPOS,NIOFPR,1,RFPBUF,NLENRFPBL,&
   &NSTARFPB(KFPCT),1,LIOFPR,IST,IEND,NPCKFFPR,NEXPBFPR,ZRFP)
ENDIF

!     2. READ THE AUXILARY FIELDS FROM POST-PROCESSING
!        ---------------------------------------------

IF (CDCONF == 'I'.AND.NFPVT0 > 0) THEN
  CALL SC2RDG(NFPROMAL,KFPCT,NFPVT0,NIOFP2,1,GFPAUXBUF,&
   &NLENAUXFPBL,NSTAFPAUX(KFPCT),1,LIOFP2,IST,IEND,NPCKFFP2,&
   &NEXPBFP2,ZAUX)
ENDIF

!     3. READ THE FIELDS TO TREAT
!        ------------------------

IF (CDCONF == 'I') THEN
  IFLDROW=NFPPHYB
  ALLOCATE(ZROW(NFPROMAL,NFPPHYB))
  ISTAFPB=NSTAPFPB(KFPCT)
  CALL SC2RDG(NFPROMAL,KFPCT,NFPPHYB,NIOFPP,1,GPFPBUF,NLENPFPBL,&
   &NSTAPFPB(KFPCT),1,LIOFPP,IST,IEND,NPCKFFPP,NEXPBFPP,ZROW)
  CLCONF='P'
ELSE
  IFLDROW=NFPDYNB
  ALLOCATE(ZROW(NFPROMAL,NFPDYNB))
  ISTAFPB=NSTADFPB(KFPCT)
  CALL SC2RDG(NFPROMAL,KFPCT,NFPDYNB,NIOFPD,1,GDFPBUF,NLENDFPBL,&
   &NSTADFPB(KFPCT),1,LIOFPD,IST,IEND,NPCKFFPD,NEXPBFPD,ZROW)
  CLCONF='D'
ENDIF

!     4. FILL THE BIPERIODICISATION BUFFER
!        ---------------------------------

ALLOCATE(CLNAME(IFLDROW))
CLNAME='????????????????'
!     KSTABUF to be used soon for safety
CALL FPFILLB(IST,IEND,NFPROMAL,KFPCT,ISTAFPB,ZROW,IFLDROW,ZRFP,&
 &NSTAFPAUX(KFPCT),ZAUX,PCBUF1,KLEN1,CLCONF,KIO,CLNAME)

DEALLOCATE(ZROW)
DEALLOCATE(CLNAME)

RETURN
END SUBROUTINE EPOS
