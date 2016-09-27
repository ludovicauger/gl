SUBROUTINE SUFPRFPBUF_GEOM

!**** *SUFPRFPBUF_GEOM*  - INITIALIZE BUFFER RFPBUF, WHICH CONTAINS THE THE OUTPUT
!                   CLIMATOLOGY AND GEOMETRY

!     PURPOSE.
!     --------
!       READ OUTPUT CLIMATOLOGY, COPY GEOMETRY THEN FILL BUFFER
!       DM-environment is the one of arrival geometry.

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPRFPBUF_GEOM*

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
!      R. El Khatib 13-Dec-2012 Fullpos buffers reshaping
!      R. El Khatib 01-Aug-2013 Optimization
!      R. El Khatib 06-07-2015 Fetch allocation of rfpbuf from _clim to
!      R. El Khatib 02-Aug-2016 recode LWIDER_DOM
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMFPC   , ONLY : LALLOFP
USE YOMFPG   , ONLY : RFPGM    ,RFPNORX  ,RFPNORY , LFPMASKL
USE YOMFPSC2 , ONLY : NFPBLOCS ,NFPROMA  ,NFPSTART ,NFPEND   ,NFPSORT
USE YOMRFPDS , ONLY : NFPVSO   ,NRFPOS   ,MFPGMO   ,MFPGNXO  ,&
 & MFPGNYO   ,MFPMASK
USE YOMRFPB  , ONLY : RFPBUF

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IEND, JBLOC, IST, JFP

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPRFPBUF_GEOM',0,ZHOOK_HANDLE)

ALLOCATE(RFPBUF(NFPROMA,0:NRFPOS,NFPBLOCS))
IF (LALLOFP) THEN
  WRITE(NULOUT,9990) 'RFPBUF    ',SIZE(RFPBUF  ),SHAPE(RFPBUF  )
ENDIF

!*       1. FILL OUTPUT GEOMETRY
!           --------------------

IF (MFPGMO  > 0 .AND. (MFPGMO <= NFPVSO .OR. MFPGMO > NRFPOS)) &
 & CALL ABOR1('SURFPBUF : INTERNAL POINTER ERROR ON MFPGMO')
IF (MFPGNXO  > 0 .AND. (MFPGNXO <= NFPVSO .OR. MFPGNXO > NRFPOS)) &
 & CALL ABOR1('SURFPBUF : INTERNAL POINTER ERROR ON MFPGNXO')
IF (MFPGNYO  > 0 .AND. (MFPGNYO <= NFPVSO .OR. MFPGNYO > NRFPOS)) &
 & CALL ABOR1('SURFPBUF : INTERNAL POINTER ERROR ON MFPGNYO')
IF (MFPMASK  > 0 .AND. (MFPMASK <= NFPVSO .OR. MFPMASK > NRFPOS)) &
 & CALL ABOR1('SURFPBUF : INTERNAL POINTER ERROR ON MFPMASK')

DO JBLOC=1,NFPBLOCS
  IST =NFPSTART(JBLOC)
  IEND=NFPEND(JBLOC)
  IF (MFPGMO  > 0) THEN
    DO JFP=IST,IEND
      RFPBUF(JFP,MFPGMO,JBLOC)=RFPGM(NFPSORT(JFP,JBLOC))
    ENDDO
    DO JFP=IEND+1,NFPROMA
      RFPBUF(JFP,MFPGMO,JBLOC)=0.0_JPRB
    ENDDO
  ENDIF
  IF (MFPGNXO  > 0) THEN
    DO JFP=IST,IEND
      RFPBUF(JFP,MFPGNXO,JBLOC)=RFPNORX(NFPSORT(JFP,JBLOC))
    ENDDO
    DO JFP=IEND+1,NFPROMA
      RFPBUF(JFP,MFPGNXO,JBLOC)=0.0_JPRB
    ENDDO
  ENDIF
  IF (MFPGNYO  > 0) THEN
    DO JFP=IST,IEND
      RFPBUF(JFP,MFPGNYO,JBLOC)=RFPNORY(NFPSORT(JFP,JBLOC))
    ENDDO
    DO JFP=IEND+1,NFPROMA
      RFPBUF(JFP,MFPGNYO,JBLOC)=0.0_JPRB
    ENDDO
  ENDIF
  IF (MFPMASK  > 0) THEN
    DO JFP=IST,IEND
      IF (LFPMASKL(NFPSORT(JFP,JBLOC))) THEN
        RFPBUF(JFP,MFPMASK,JBLOC)=1._JPRB
      ELSE
        RFPBUF(JFP,MFPMASK,JBLOC)=0._JPRB
      ENDIF
    ENDDO
    DO JFP=IEND+1,NFPROMA
      RFPBUF(JFP,MFPMASK,JBLOC)=0.0_JPRB
    ENDDO
  ENDIF
ENDDO

IF (ALLOCATED(LFPMASKL)) DEALLOCATE(LFPMASKL)
IF (ALLOCATED(RFPGM)) DEALLOCATE(RFPGM)
IF (ALLOCATED(RFPNORX)) DEALLOCATE(RFPNORX)
IF (ALLOCATED(RFPNORY)) DEALLOCATE(RFPNORY)
! ---------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

IF (LHOOK) CALL DR_HOOK('SUFPRFPBUF_GEOM',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPRFPBUF_GEOM
