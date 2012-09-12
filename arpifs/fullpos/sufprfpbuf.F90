SUBROUTINE SUFPRFPBUF

!**** *SUFPRFPBUF*  - INITIALIZE BUFFER RFPBUF, WHICH CONTAINS THE THE OUTPUT
!                   CLIMATOLOGY AND GEOMETRY

!     PURPOSE.
!     --------
!       READ OUTPUT CLIMATOLOGY, COPY GEOMETRY THEN FILL BUFFER
!       DM-environment is the one of arrival geometry.

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPRFPBUF*

!        EXPLICIT ARGUMENTS
!        --------------------
!          None

!        IMPLICIT ARGUMENTS
!        --------------------
!        See lower #include.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      R. El Khatib : 03-01-29 Remove SM aspects.
!      R. El Khatib : 03-04-17 Fullpos improvments
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      K. Yessad    : 31-01-2007 Cleanings + use DISGRIDFP.
!      R. El Khatib 31-Aug-2012 new E-zone management
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMFPC   , ONLY : NFPCLI
USE YOMFPG   , ONLY : RFPGM    ,RFPNORX  ,RFPNORY  ,NFPRGPG  ,NFPRGPL  ,&
 & NFPRGPLX
USE YOMFPSC2 , ONLY : NFPBLOCS ,NFPROMA  ,NFPSTART ,NFPEND   ,NFPSORT
USE YOMRFPDS , ONLY : MFPVSO   ,NFPVSO   ,NRFPOS   ,MFPGMO   ,MFPGNXO  ,&
 & MFPGNYO  
USE YOMRFPB  , ONLY : NLENRFPB ,RFPBUF   ,NSTARFPB
USE YOMCT0   , ONLY : NPROC    ,LARPEGEF ,LALLOPR
USE YOMMP    , ONLY : MYPROC   ,NSTRIN
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMFPGIND, ONLY : NFPRGPIND,NFPRGPNUM

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZFIELD(NFPRGPLX,NRFPOS)
REAL(KIND=JPRB) :: ZFIELDG(NFPRGPG,NRFPOS)
REAL(KIND=JPRB) :: ZFP(NFPROMA,NRFPOS)
INTEGER(KIND=JPIM) :: IAFPIO(NFPVSO)
LOGICAL :: LLMASK(NFPVSO)
INTEGER(KIND=JPIM) :: IC_DISGRIDFP

INTEGER(KIND=JPIM) :: IEND, JBLOC, &
 & IST, ISTRIN, JFIELD, JFLD, JFP  
INTEGER(KIND=JPIM) :: INFG, INFL, INFD(NPROC), IFLDOFF(NPROC)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "disgridfp.intfb.h"
#include "rdclimo.intfb.h"
#include "rdecclimo.intfb.h"
#include "sc2wrgfp.intfb.h"
#include "sufpsc2b.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPRFPBUF',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1. READ OR COMPUTE OUTPUT CLIMATOLOGY
!           ----------------------------------

! ky: IC_DISGRIDFP=2: call to DISGRIDFP, one call for all NFPVSO fields.
!     IC_DISGRIDFP=1: call to DISGRIDFP, one call per field.
IC_DISGRIDFP=1

IF (NFPCLI <= 1) THEN
  ! so few fields
  ISTRIN=1
ELSE
  ! it is worth distributing       
  ISTRIN=NSTRIN
ENDIF

IF (NFPVSO > 0) THEN

  IAFPIO(:) = -999
  LLMASK(:) = .FALSE.
  DO JFIELD=1,NFPVSO
    IAFPIO(JFIELD) = MOD(JFIELD-1,ISTRIN)+1
    LLMASK(JFIELD) = MYPROC /= IAFPIO(JFIELD)
  ENDDO

  IF (MYPROC <= ISTRIN) THEN
    ! "input" processors read the global fields
    IF (.NOT.LARPEGEF) THEN
      CALL RDECCLIMO(ZFIELDG,NFPRGPG,NFPVSO,MFPVSO,NFPCLI,LLMASK)
    ELSE
      CALL RDCLIMO(ZFIELDG,NFPRGPG,NFPVSO,&
       & MFPVSO,NFPCLI,LLMASK)  
    ENDIF
  ENDIF

  IF (NPROC == 1) THEN
    ! Data transfers
    DO JFLD=1,NFPVSO
      ZFIELD(1:NFPRGPL,JFLD)=ZFIELDG(1:NFPRGPL,JFLD)
    ENDDO
  ELSE

    IF (IC_DISGRIDFP == 2) THEN

      ! One call of DISGRIDFP for all fields.
      !  Probably more efficient than IC_DISGRIDFP=1.
      !  Coding not yet complete.
      INFG=NFPVSO
      INFL=0
      DO JFIELD=1,NFPVSO
        IF (.NOT.LLMASK(JFIELD)) INFL=INFL+1
      ENDDO
      INFD(1:NPROC)=1 !! ky: not OK, I don't know what to put in!
      IFLDOFF(1:NPROC)=0 !! ky: not OK, I don't know what to put in!
      CALL DISGRIDFP(MTAGDISTGP,INFG,NFPRGPG,NFPRGPL,NFPRGPLX,INFL, &
       & NFPRGPIND,NFPRGPNUM,INFD,IFLDOFF,ZFIELDG(1:NFPRGPG,1:NFPVSO), &
       & ZFIELD(1:NFPRGPL,1:NFPVSO))

    ELSEIF (IC_DISGRIDFP == 1) THEN

      ! One call of DISGRIDFP per field.
      INFG=1
      IFLDOFF(1:NPROC)=0
      DO JFIELD=1,NFPVSO
        ! INFL is 1 when the current proc has read the field number JFIELD via
        !  RDCLIMO/RDECCLIMO, 0 otherwise (if 0, DISGRIDFP only receives data)
        IF (.NOT.LLMASK(JFIELD)) THEN
          INFL=1
        ELSE
          INFL=0
        ENDIF
        ! INFD is 1 for the proc which reads the field number JFIELD via
        !  RDCLIMO/RDECCLIMO, 0 otherwise.
        INFD(1:NPROC)=0
        INFD(IAFPIO(JFIELD))=1
        CALL DISGRIDFP(MTAGDISTGP,INFG,NFPRGPG,NFPRGPL,NFPRGPLX,INFL, &
         & NFPRGPIND,NFPRGPNUM,INFD,IFLDOFF,ZFIELDG(1,JFIELD),ZFIELD(1,JFIELD))
      ENDDO

    ENDIF

  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       2. COPY OUTPUT GEOMETRY
!           --------------------

DO JFP=1,NFPRGPL
  IF (MFPGMO  > 0) ZFIELD(JFP,MFPGMO )=RFPGM  (JFP)
  IF (MFPGNXO > 0) ZFIELD(JFP,MFPGNXO)=RFPNORX(JFP)
  IF (MFPGNYO > 0) ZFIELD(JFP,MFPGNYO)=RFPNORY(JFP)
ENDDO

IF (ALLOCATED(RFPGM)) DEALLOCATE(RFPGM)
IF (ALLOCATED(RFPNORX)) DEALLOCATE(RFPNORX)
IF (ALLOCATED(RFPNORY)) DEALLOCATE(RFPNORY)

!     ------------------------------------------------------------------

!*       3. INITIALIZE BUFFER/WORKFILE
!           --------------------------

!*       3.2 ALLOCATE BUFFER

ALLOCATE(NSTARFPB(NFPBLOCS))
CALL SUFPSC2B(NRFPOS,NSTARFPB,NLENRFPB,NFPROMA,NFPBLOCS)
ALLOCATE(RFPBUF(NLENRFPB))
IF (LALLOPR) THEN
  WRITE(NULOUT,9990) 'NSTARFPB  ',SIZE(NSTARFPB),SHAPE(NSTARFPB)
  WRITE(NULOUT,9990) 'RFPBUF    ',SIZE(RFPBUF  ),SHAPE(RFPBUF  )
ENDIF

!*       3.3 FILL BUFFER AND WRITE RECORD

DO JBLOC=1,NFPBLOCS

  IST =NFPSTART(JBLOC)
  IEND=NFPEND(JBLOC)

  DO JFLD=1,NRFPOS
    DO JFP=IST,IEND
      ZFP(JFP,JFLD)=ZFIELD(NFPSORT(JFP,JBLOC),JFLD)
    ENDDO
    DO JFP=IEND+1,NFPROMA
      ZFP(JFP,JFLD)=0.0_JPRB
    ENDDO
  ENDDO

  CALL SC2WRGFP(NFPROMA,NRFPOS,RFPBUF,NSTARFPB(JBLOC),IST,IEND,ZFP)

ENDDO

! ---------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

IF (LHOOK) CALL DR_HOOK('SUFPRFPBUF',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPRFPBUF
