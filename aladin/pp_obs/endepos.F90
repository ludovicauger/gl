SUBROUTINE ENDEPOS(KEBLOCK,CDCONF,PEZOAUX,KLENAUX,KIOAUX,KPCKAUX,&
                   &KEXPAUX,LDIOAUX,KSTAAUX)

#include "tsmbkind.h"

USE PTRFPB2  , ONLY : MATS0    ,MAHS0    ,MATSI    ,MAFIS    ,&
            &MASDO    ,MADOU    ,MADOV    ,MAACT    ,NFPVT0
USE YOMAFN   , ONLY : CNAMPDS  ,CNAMCDS  ,CNAMXDS  ,CNAM3DS  ,&
            &CNAM2DS  ,CNFIS    ,CNLSM    ,CNRDST   ,CNSDOG   ,&
            &CNST
USE YOMFPEZO , ONLY : NFPROMEL ,EZOBUF   ,NFPEL    ,EFPBUF   ,&
           &NFPEBLKS  ,NSTAEDFPB,NSTAEPFPB,NSTAEFPB ,NLENEFPBL,&
           &NLENEDFPBL,NLENEPFPBL
USE YOMFPIOE , ONLY : CIOFPE   ,NIOFPE   ,NBLIOFPE ,NIOBFFPE ,&
            &NPCKFFPE ,NEXPBFPE ,LIOFPEZO ,NIOFPED  ,NIOFPEP  ,&
            &NBLIOEDFP,NBLIOEPFP,CIOFPEP  ,CIOFPED  ,LIOFPED  ,&
            &LIOFPEP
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
!       *CALL* *ENDEPOS(KEBLOCK,CDCONF,PEZOAUX,KLENAUX,KIOAUX,KPCKAUX,
!                       KEXPAUX,LDIOAUX,KSTAAUX)*

!     EXPLICIT ARGUMENTS
!     --------------------
!        KEBLOCK : working block number
!        CDCONF  : configuration of work ; 'I' for physical fields ; else dynamical fields
!        PEZOAUX : secondary E-zone buffer
!        KLENAUX : secondary E-zone buffer length          "
!        KIOAUX  : workfile unit number for secondary E-zone data
!        KPCKAUX : packing factor for secondary E-zone data
!        KEXPAUX : number of bits for exponent when packing secondary E-zone data
!        LDIOAUX : .TRUE. if I/O scheme on secondary E-zone data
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
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

CHARACTER*1, INTENT(IN) :: CDCONF
LOGICAL,   INTENT(IN) :: LDIOAUX
INTEGER_M,   INTENT(IN) :: KLENAUX, KPCKAUX, KEXPAUX, KIOAUX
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

CHARACTER*16 CLNAME(NFPVT0)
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
#include "sc2rdg.h"
#include "sc2wrg.h"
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
      CLD(JFLD)=CNAM3DS(NFLDFPL(JFLD))
    ELSE
!           2D field
      LL3D(JFLD)=.FALSE.
      CLP(JFLD)=CNAM2DS(NFLDFPL(JFLD))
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
!       Aux fields names
  CLNAME(:)=' '
  IF (MAFIS > 0) THEN
!         Interpolated orography
    CLNAME(MAFIS)=CNFIS
  ENDIF
  IF (MATS0 > 0) THEN
!         Surface temperature
    CLNAME(MATS0)=CNST
  ENDIF
  IF (MATSI > 0) THEN
!         Interpolated surface temperature
    CLNAME(MATSI)=CNRDST
  ENDIF
  IF (MAHS0 > 0) THEN
!         Relative surface moisture
    CLNAME(MAHS0)='SURFHUMI.RELATIV'
  ENDIF
  IF (MASDO > 0) THEN
!         Standard deviation of orography (times g)
    CLNAME(MASDO)=CNSDOG
  ENDIF
  IF (MADOU > 0) THEN
!         First component of vector anisotropy
    CLNAME(MADOU)='SURF.U.ANISO.DIR'
  ENDIF
  IF (MADOV > 0) THEN
!         Second component of vector anisotropy
    CLNAME(MADOV)='SURF.V.ANISO.DIR'
  ENDIF
  IF (MAACT > 0) THEN
!         Land-sea mask
    CLNAME(MAACT)=CNLSM
  ENDIF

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

  CALL SC2RDG(NFPROMEL,KEBLOCK,NFPDYNB,NIOFPED,1,EZOBUF,&
   &NLENEDFPBL,NSTAEDFPB(KEBLOCK),1,LIOFPED,IST,IEND,NPCKFFPE,&
   &NEXPBFPE,ZROWE)

  CALL FPCORDYN(IFIELDS,IST,IEND,ZROWE,IFLDROW,NFPROMEL,LL3D,CLD,CLP)

  CALL SC2WRG(NFPROMEL,KEBLOCK,NFPDYNB,NIOFPED,1,EZOBUF,&
   &NLENEDFPBL,NSTAEDFPB(KEBLOCK),1,LIOFPED,IST,IEND,NPCKFFPE,&
   &NEXPBFPE,ZROWE)

ELSE

!       Read climatology & geometry

  IF (NRFPOS > 0) THEN

    CALL SC2RDG(NFPROMEL,KEBLOCK,NRFPOS,NIOFPE,1,EFPBUF,&
     &NLENEFPBL,NSTAEFPB(KEBLOCK),1,LIOFPEZO,IST,IEND,NPCKFFPE,&
     &NEXPBFPE,ZRFPE)

  ENDIF

!       Then read and correct auxilary fields

  ICLAC(:)=0

  IF (NFPVT0 > 0) THEN

    CALL SC2RDG(NFPROMEL,KEBLOCK,NFPVT0,KIOAUX,1,PEZOAUX,&
     &KLENAUX,KSTAAUX,1,LDIOAUX,IST,IEND,KPCKAUX,KEXPAUX,ZAUXE)
    IF (NFPCLI > 0) THEN
!           Overwrite constant fields with climatology :
      CALL FPCLIPHY(NFPVT0,IST,IEND,ZAUXE,NFPVT0,NFPROMEL,&
       &LLCLIAUX,ZRFPE,NRFPOS,CLNAME)
    ENDIF
    IDUMM=1
    LLDUMM=.FALSE.
    CALL FPCORPHY(IST,IEND,NFPROMEL,NFPVT0,NFPVT0,ZAUXE,IDUMM,&
     &ZDUMM,ICLAC,NRFPOS,ZRFPE,CLNAME,LLDUMM)

  ENDIF

!       Finally read, correct and write back physical fields

  CALL SC2RDG(NFPROMEL,KEBLOCK,NFPPHYB,NIOFPEP,1,EZOBUF,&
   &NLENEPFPBL,NSTAEPFPB(KEBLOCK),1,LIOFPEP,IST,IEND,NPCKFFPE,&
   &NEXPBFPE,ZROWE)


  IF (NFPCLI > 0) THEN
    CALL FPCLIPHY(IFIELDS,IST,IEND,ZROWE,IFLDROW,NFPROMEL,LLCLI,&
     &ZRFPE,NRFPOS,CLP)
  ENDIF
  ALLOCATE(IKIND(IFIELDS))
  IKIND(:)=1
  CALL FPNILPHY(IFIELDS,IST,IEND,ZROWE,IFLDROW,NFPROMEL,LLNIL,&
   &ZAUXE,NFPVT0,CLP,IKIND)
  DEALLOCATE(IKIND)
  LLAUX=.TRUE.
  CALL FPCORPHY(IST,IEND,NFPROMEL,IFIELDS,IFLDROW,ZROWE,NFPVT0,&
   &ZAUXE,ICLAC,NRFPOS,ZRFPE,CLP,LLAUX)

  CALL SC2WRG(NFPROMEL,KEBLOCK,NFPPHYB,NIOFPEP,1,EZOBUF,&
   &NLENEPFPBL,NSTAEPFPB(KEBLOCK),1,LIOFPEP,IST,IEND,NPCKFFPE,&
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
