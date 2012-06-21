SUBROUTINE ENDEPOS(KEBLOCK,CDCONF,PEZOAUX,KLENAUX,KPCKAUX,&
                   &KEXPAUX,KSTAAUX)

#include "tsmbkind.h"

USE PTRFPB2  , ONLY : CFPVT0   ,NFPVT0
USE YOMAFN   , ONLY : CNAMPDS  ,CNAMCDS  ,CNAMXDS
USE YOMFPEZO , ONLY : NFPROMEL ,EZOBUF   ,NFPEL    ,EFPBUF   ,&
           &NFPEBLKS  ,NSTAEDFPB,NSTAEPFPB,NSTAEFPB ,NLENEFPBL,&
           &NLENEDFPBL,NLENEPFPBL
USE YOMFPIOE , ONLY : NPCKFFPE ,NEXPBFPE
USE YOMDIM   , ONLY : NFPPHYB  ,NFPDYNB
USE YOMRFPDS , ONLY : NRFPOS
USE YOMFP4L  , ONLY : NDYNFPL  ,NGT0FPL  ,NGT03FPL ,NSPAFPL  ,&
            &NSPDFPL  ,NAUX3FPL ,NFLDFPL
USE YOMFP4   , ONLY : NGT0FPB  ,NGT03FP  ,NSPAFP    ,NSPDFP  ,&
            &NAUX3FP  ,NPHYFPB  ,NCFUFPB  ,NXFUFPB
USE YOMFPC   , ONLY : NFPCLI
USE PTRFP4   , ONLY : NFLDFPD  ,NFLDFPP
USE YOMCT0   , ONLY : LALLOPR
USE YOMLUN   , ONLY : NULOUT

#ifdef DOC

!**** *ENDEPOS*  - Reads biperiodicized ezone fields, corrections,
!                  writes back to final buffer/workfile (EZOBUF)
!                  to be for later use in wrhfpdm/sm (Full-POS)

!**   INTERFACE.
!     ----------
!       *CALL* *ENDEPOS(KEBLOCK,CDCONF,PEZOAUX,KLENAUX,KPCKAUX,
!                       KEXPAUX,KSTAAUX)*

!     EXPLICIT ARGUMENTS
!     --------------------
!        KEBLOCK : working block number
!        CDCONF  : configuration of work ; 'I' for physical fields ; else dynamical fields
!        PEZOAUX : secondary E-zone buffer
!        KLENAUX : secondary E-zone buffer length          "
!        KPCKAUX : packing factor for secondary E-zone data
!        KEXPAUX : number of bits for exponent when packing secondary E-zone data
!        KSTAAUX : start adress of current block in secondary E-zone buffer

!     IMPLICIT ARGUMENTS
!     ------------------
See above USE

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!       Calls FPNILPHY,FPCORPHY,FPCLIPHY,FPCORDYN
!       Is called by FPEZO2M.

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
!        J. Boutahar: 2000-03-01:new treatment of the Lakes in Fullpos
!        R. El Khatib : 00-04-13 IKIND for fpnilphy
!        R. Randriamampianina remove all *IO* 
!        R. El Khatib : 00-08-23 CFPVT0
!        R. El Khatib : 00-08-18 derived type
!        R. El Khatib : 01-03-26 change IKIND to prevent unexpected abort
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

CHARACTER*1, INTENT(IN) :: CDCONF
INTEGER_M,   INTENT(IN) :: KLENAUX, KPCKAUX, KEXPAUX
INTEGER_M,   INTENT(IN) :: KEBLOCK, KSTAAUX
REAL_B,      INTENT(IN) :: PEZOAUX(KLENAUX)

!     * output climatology and geometry:
REAL_B :: ZRFPE(NFPROMEL,NRFPOS)

!     * auxilary surface fields
REAL_B :: ZAUXE(NFPROMEL,NFPVT0), ZDUMM(NFPROMEL,1)

!     * output fields:
REAL_B, ALLOCATABLE :: ZROWE(:,:)

!     Handling horizontal interpolations of physical fields :
!     LLCLI=.T. if the field is overwritten by the climatology
!     LLNIL=.T. if the field cannot be "directly" interpolated

LOGICAL LLCLIAUX(NFPVT0)
LOGICAL, ALLOCATABLE :: LLCLI(:), LLNIL(:)
LOGICAL, ALLOCATABLE :: LL3D(:)
CHARACTER(LEN=16), ALLOCATABLE :: CLP(:)
CHARACTER(LEN=12), ALLOCATABLE :: CLD(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAUX3, IDUMM, IEND, IFIELDS, IFLDROW, ISPA2,&
             &ISPA3, ISPD, IST, JE, JFLD
INTEGER_M :: ICLAC(NFPROMEL)
INTEGER_M, ALLOCATABLE :: IKIND(:)

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLAUX, LLDUMM

INTERFACE
#include "sc2rdgfp.h"
#include "sc2wrgfp.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       0. FIND DEPTH OF WORK
!           ------------------

IST=1
DO JE=1,NFPEL,NFPROMEL
  IF ( (JE-1)/NFPROMEL+1  ==  KEBLOCK ) THEN
    IEND=MIN(NFPROMEL,NFPEL-JE+1)
    EXIT
  ENDIF
ENDDO


!*       1. PREPARATIONS AND ALLOCATIONS
!           ----------------------------

IF (CDCONF /= 'I') THEN

!       1.1 DYNAMICS

!       Dimensions :
  IFLDROW=NFPDYNB
  IFIELDS=NDYNFPL
!       Descriptors :
  ALLOCATE(CLP (IFIELDS))
  ALLOCATE(CLD (IFIELDS))
  ALLOCATE(LL3D(IFIELDS))
  ISPA2=NGT0FPL-NGT03FPL
  ISPA3=NSPAFPL-ISPA2
  ISPD =NSPDFPL
  IAUX3=NAUX3FPL
!       fields are stored in the following order :
!       ISPA3 ISPD ISPA2 IAUX3 IAUX2
  DO JFLD=1,IFIELDS
    IF ((JFLD <= ISPA3+ISPD).OR.&
     &(JFLD > ISPA3+ISPD+ISPA2.AND.&
     &JFLD <= ISPA3+ISPD+ISPA2+IAUX3)) THEN
!           3D field
      LL3D(JFLD)=.TRUE.
    ELSE
!           2D field
      LL3D(JFLD)=.FALSE.
    ENDIF
  ENDDO

ELSE

!       1.2 PHYSICS

!       Dimensions :
  IFLDROW=NFPPHYB
  IFIELDS=NPHYFPB+NCFUFPB+NXFUFPB
!       Descriptors :
  ALLOCATE(CLP(IFIELDS))
  ALLOCATE(CLD(IFIELDS))
  ALLOCATE(LL3D(IFIELDS))
  LL3D(:)=.FALSE.
  DO JFLD=1,IFIELDS
    IF (NPHYFPB > 0.AND.JFLD <= NPHYFPB) THEN
      CLP(JFLD)=CNAMPDS(NFLDFPP(JFLD))
    ELSEIF (NCFUFPB > 0.AND.JFLD > NPHYFPB.AND.JFLD <= NPHYFPB+NCFUFPB) THEN
      CLP(JFLD)=CNAMCDS(NFLDFPP(JFLD))
    ELSEIF (NXFUFPB > 0.AND.JFLD > NPHYFPB+NCFUFPB) THEN
      CLP(JFLD)=CNAMXDS(NFLDFPP(JFLD))
    ENDIF
  ENDDO

ENDIF

ALLOCATE(ZROWE(NFPROMEL,IFLDROW))
IF (LALLOPR) THEN
  WRITE(NULOUT,9990) 'ZROWE     ',SIZE(ZROWE),SHAPE(ZROWE)
ENDIF
ALLOCATE(LLCLI (IFIELDS))
ALLOCATE(LLNIL (IFIELDS))



!*       2. READ FIELDS, CORRECT THEM AND WRITE BACK
!           ----------------------------------------


IF (CDCONF /= 'I') THEN

!       Read, correct and write back dynamical fields

  CALL SC2RDGFP(NFPROMEL,KEBLOCK,NFPDYNB,1,EZOBUF,&
   &NLENEDFPBL,NSTAEDFPB(KEBLOCK),1,IST,IEND,NPCKFFPE,&
   &NEXPBFPE,ZROWE)

  CALL FPCORDYN(IFIELDS,IST,IEND,ZROWE,IFLDROW,NFPROMEL,LL3D,NFLDFPL)

  CALL SC2WRGFP(NFPROMEL,KEBLOCK,NFPDYNB,1,EZOBUF,&
   &NLENEDFPBL,NSTAEDFPB(KEBLOCK),1,IST,IEND,NPCKFFPE,&
   &NEXPBFPE,ZROWE)

ELSE

!       Read climatology & geometry

  IF (NRFPOS > 0) THEN

    CALL SC2RDGFP(NFPROMEL,KEBLOCK,NRFPOS,1,EFPBUF,&
     &NLENEFPBL,NSTAEFPB(KEBLOCK),1,IST,IEND,NPCKFFPE,&
     &NEXPBFPE,ZRFPE)

  ENDIF

!       Then read and correct auxilary fields

  ICLAC(:)=0

  IF (NFPVT0 > 0) THEN

    CALL SC2RDGFP(NFPROMEL,KEBLOCK,NFPVT0,1,PEZOAUX,&
     &KLENAUX,KSTAAUX,1,IST,IEND,KPCKAUX,KEXPAUX,ZAUXE)
    IF (NFPCLI > 0) THEN
!           Overwrite constant fields with climatology :
      CALL FPCLIPHY(NFPVT0,IST,IEND,ZAUXE,NFPVT0,NFPROMEL,&
       &LLCLIAUX,ZRFPE,NRFPOS,CFPVT0)
    ENDIF
    IDUMM=1
    LLDUMM=.FALSE.
    CALL FPCORPHY(IST,IEND,NFPROMEL,NFPVT0,NFPVT0,ZAUXE,IDUMM,&
     &ZDUMM,ICLAC,NRFPOS,ZRFPE,CFPVT0,LLDUMM)

  ENDIF

!       Finally read, correct and write back physical fields

  CALL SC2RDGFP(NFPROMEL,KEBLOCK,NFPPHYB,1,EZOBUF,&
   &NLENEPFPBL,NSTAEPFPB(KEBLOCK),1,IST,IEND,NPCKFFPE,&
   &NEXPBFPE,ZROWE)


  IF (NFPCLI > 0) THEN
    CALL FPCLIPHY(IFIELDS,IST,IEND,ZROWE,IFLDROW,NFPROMEL,LLCLI,&
     &ZRFPE,NRFPOS,CLP)
  ENDIF
  ALLOCATE(IKIND(IFIELDS))
  IKIND(:)=-9
  CALL FPNILPHY(IFIELDS,IST,IEND,ZROWE,IFLDROW,NFPROMEL,LLNIL,&
   &ZAUXE,NFPVT0,CLP,IKIND)
  DEALLOCATE(IKIND)
  LLAUX=.TRUE.
  CALL FPCORPHY(IST,IEND,NFPROMEL,IFIELDS,IFLDROW,ZROWE,NFPVT0,&
   &ZAUXE,ICLAC,NRFPOS,ZRFPE,CLP,LLAUX)

  CALL SC2WRGFP(NFPROMEL,KEBLOCK,NFPPHYB,1,EZOBUF,&
   &NLENEPFPBL,NSTAEPFPB(KEBLOCK),1,IST,IEND,NPCKFFPE,&
   &NEXPBFPE,ZROWE)

ENDIF


!*       3. DEALLOCATIONS
!           -------------

DEALLOCATE(CLP)
DEALLOCATE(CLD)
DEALLOCATE(LL3D)
DEALLOCATE(LLNIL)
DEALLOCATE(LLCLI)
DEALLOCATE(ZROWE)
IF (LALLOPR) THEN
  WRITE(NULOUT,9991) 'ZROWE    '
ENDIF

9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ENDEPOS
