SUBROUTINE WGSACOV(PCV,PCD,PCT,PCQ,PCO3,NFLEV,NSMAX,CDFIC,CDTYP,LDOZONE,KSTART,KHOUR)

!         Write sets of vertical covariances in STABAL96 or NONSEP93
!         style (depending on cdtyp argument)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: NFLEV,NSMAX
REAL(KIND=JPRB),    INTENT(IN) :: PCV(NFLEV,NFLEV,0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN) :: PCD(NFLEV,NFLEV,0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN) :: PCT(NFLEV+1,NFLEV+1,0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN) :: PCQ(NFLEV,NFLEV,0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN) :: PCO3(NFLEV,NFLEV,0:NSMAX)
CHARACTER(LEN=*),   INTENT(IN) :: CDFIC,CDTYP
LOGICAL,            INTENT(IN) :: LDOZONE
INTEGER(KIND=JPIM), INTENT(IN) :: KSTART, KHOUR

INTEGER(KIND=JPIM), PARAMETER :: JPLUN=67
INTEGER(KIND=JPIM) :: JN, JK, JJ
REAL(KIND=JPRB) :: ZPRES(NFLEV+1)
CHARACTER(LEN=10) :: CLID
CHARACTER(LEN=70) :: CLCOM

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    ---------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WGSACOV',0,ZHOOK_HANDLE)

!          1. Write GSA file for Jb, STABAL96 version
DO JJ=1,NFLEV+1
  ZPRES(JJ)=REAL(JJ,KIND=JPRB)
ENDDO


IF (CDTYP=='STABAL96') THEN

!               Write GSA file header

  PRINT*,'Writing out stabal96 vertical covariances on GSA file ',CDFIC
  OPEN(JPLUN,FILE=CDFIC,FORM='UNFORMATTED')
  CLID='STABAL96'
  PRINT*,' ID=',clid
  WRITE(JPLUN) CLID
  CLCOM='cy19t1 covariances redone by Jean-Noel Thepaut'
  PRINT*,' Comment=',clcom
  WRITE(JPLUN) CLCOM
!       WMO centre, YYMMDD date, HHMMSS time, INBSET
!       centre=98->ECMWF
!       centre=85->Meteo-France
!       Ozone covs are only written if necessary
  IF (LDOZONE) THEN
    WRITE(JPLUN) 98,KSTART,KHOUR*10000,5
  ELSE
    WRITE(JPLUN) 85,KSTART,KHOUR*10000,4
  ENDIF

!                Write GSA set 1 : cov vor

  PRINT*,' writing a set of vert vor/vor covs at T',nsmax
!       INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDEF
!                       1->vert bg covs  2->according to wave n  1->n
  WRITE(JPLUN) NSMAX+1,45,1,2,1
!      IDIM1/2                      IPAR1/2         ICOR1/2
!      nflev/nflev->vert matrices   4/4->vor/vor    1/1->press levels
  WRITE(JPLUN) NFLEV,NFLEV,4,4,1,1
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
!      GSA matrices, one per total wavenumber
  DO JN=0,NSMAX
    WRITE(JPLUN) REAL(JN,KIND=JPRB)
    WRITE(JPLUN) ((PCV(JK,JJ,JN),JK=1,NFLEV),JJ=1,NFLEV),3141592
  ENDDO

!                Write GSA set 2 : cov divu

  PRINT*,' writing a set of vert divu/divu covs at T',nsmax
!       INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDEF
!                       1->vert bg covs  2->according to wave n  1->n
  WRITE(JPLUN) NSMAX+1,45,1,2,1
!      IDIM1/2                      IPAR1/2           ICOR1/2
!      nflev/nflev->vert matrices   12/12->divu/divu  1/1->press levels
  WRITE(JPLUN) NFLEV,NFLEV,12,12,1,1
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
!      GSA matrices, one per total wavenumber
  DO JN=0,NSMAX
    WRITE(JPLUN) REAL(JN,KIND=JPRB)
    WRITE(JPLUN) ((PCD(JK,JJ,JN),JK=1,NFLEV),JJ=1,NFLEV),3141592
  ENDDO

!                Write GSA set 3 : cov Tpsu

  PRINT*,' writing a set of vert Tpsu/Tpsu covs at T',nsmax
!       INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDEF
!                       1->vert bg covs  2->according to wave n  1->n
  WRITE(JPLUN) NSMAX+1,45,1,2,1
!      IDIM1/2                      IPAR1/2           ICOR1/2
!     nflev+/nflev+->vert matrices   14/14->Tpsu/Tpsu  1/1->press levels
  WRITE(JPLUN) NFLEV+1,NFLEV+1,14,14,1,1
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV+1)
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV+1)
!      GSA matrices, one per total wavenumber
  DO JN=0,NSMAX
    WRITE(JPLUN) REAL(JN,KIND=JPRB)
  WRITE(JPLUN) ((PCT(JK,JJ,JN),JK=1,NFLEV+1),JJ=1,NFLEV+1),3141592
  ENDDO

!                 Write GSA set 4 : cov q

  PRINT*,' writing a set of vert q/q covs at T',nsmax
!       INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDEF
!                       1->vert bg covs  2->according to wave n  1->n
  WRITE(JPLUN) NSMAX+1,45,1,2,1
!      IDIM1/2                      IPAR1/2           ICOR1/2
!      nflev/nflev->vert matrices   3/3->q,q          1/1->press levels
  WRITE(JPLUN) NFLEV,NFLEV,3,3,1,1
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
!      GSA matrices, one per total wavenumber
  DO JN=0,NSMAX
    WRITE(JPLUN) REAL(JN,KIND=JPRB)
    WRITE(JPLUN) ((PCQ(JK,JJ,JN),JK=1,NFLEV),JJ=1,NFLEV),3141592
  ENDDO

!                 Write GSA set 5 : cov O3

  IF (LDOZONE) THEN
    PRINT*,' writing a set of vert O3/O3 covs at T',nsmax
!       INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDEF
!                       1->vert bg covs  2->according to wave n  1->n
    WRITE(JPLUN) NSMAX+1,45,1,2,1
!      IDIM1/2                      IPAR1/2           ICOR1/2
!      nflev/nflev->vert matrices   7/7->O3,O3        1/1->press levels
    WRITE(JPLUN) NFLEV,NFLEV,7,7,1,1
    WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
    WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
!      GSA matrices, one per total wavenumber
    DO JN=0,NSMAX
    WRITE(JPLUN) REAL(JN,KIND=JPRB)
    WRITE(JPLUN) ((PCO3(JK,JJ,JN),JK=1,NFLEV),JJ=1,NFLEV),3141592
    ENDDO
  ENDIF

  PRINT*,'GSA file written ok.'
  CLOSE(JPLUN)
!      -------------------------------------------------------

!             2. Write GSA file for Jb, NONSEP93 version

!         Note : only the first 2 sets are used by Jb.
!          the 2 other ones are left for diagnostic purposes, e.g.
!          to evaluate the unexplained variance in STABAL96 formulation,
!          or for the separable Jb.


ELSEIF (CDTYP=='NONSEP93') THEN
  IF (LDOZONE) CALL ABOR1('OZONE NOT SUPPORTED WITH NONSEP93 JB.')

!               Write GSA file header

  PRINT*,'Writing out nonsep93 vertical covariances on GSA file ',CDFIC
  OPEN(JPLUN,FILE=CDFIC,FORM='UNFORMATTED')
  CLID='NONSEP93'
  PRINT*,' ID=',clid
  WRITE(JPLUN) CLID
  CLCOM='nonsep93 covariances redone by F.Bouttier, exp571'
  PRINT*,' Comment=',clcom
  WRITE(JPLUN) CLCOM
!       WMO centre, YYMMDD date, HHMMSS time, INBSET
!       centre=98->ECMWF
  WRITE(JPLUN) 98,KSTART,KHOUR*10000,4

!                Write GSA set 1 : cov Tpsu

  PRINT*,' writing a set of vert Tps/Tps total covs at T',nsmax
!       INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDEF
!                       1->vert bg covs  2->according to wave n  1->n
  WRITE(JPLUN) NSMAX+1,45,1,2,1
!      IDIM1/2                      IPAR1/2           ICOR1/2
!     nflev+/nflev+->vert matrices   2/2->Tps/Tps      1/1->press levels
  WRITE(JPLUN) NFLEV+1,NFLEV+1,2,2,1,1
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV+1)
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV+1)
!      GSA matrices, one per total wavenumber
  DO JN=0,NSMAX
    WRITE(JPLUN) REAL(JN,KIND=JPRB)
  WRITE(JPLUN) ((PCT(JK,JJ,JN),JK=1,NFLEV+1),JJ=1,NFLEV+1),3141592
  ENDDO

!                 Write GSA set 2 : cov q

  PRINT*,' writing a set of vert q/q covs at T',nsmax
!       INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDEF
!                       1->vert bg covs  2->according to wave n  1->n
  WRITE(JPLUN) NSMAX+1,45,1,2,1
!      IDIM1/2                      IPAR1/2           ICOR1/2
!      nflev/nflev->vert matrices   3/3->q,q          1/1->press levels
  WRITE(JPLUN) NFLEV,NFLEV,3,3,1,1
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
!      GSA matrices, one per total wavenumber
  DO JN=0,NSMAX
    WRITE(JPLUN) REAL(JN,KIND=JPRB)
    WRITE(JPLUN) ((PCQ(JK,JJ,JN),JK=1,NFLEV),JJ=1,NFLEV),3141592
  ENDDO

!                Write GSA set 3 : cov vor

  PRINT*,' writing a set of vert vor/vor covs at T',nsmax
!       INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDEF
!                       1->vert bg covs  2->according to wave n  1->n
  WRITE(JPLUN) NSMAX+1,45,1,2,1
!      IDIM1/2                      IPAR1/2         ICOR1/2
!      nflev/nflev->vert matrices   4/4->vor/vor    1/1->press levels
  WRITE(JPLUN) NFLEV,NFLEV,4,4,1,1
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
!      GSA matrices, one per total wavenumber
  DO JN=0,NSMAX
    WRITE(JPLUN) REAL(JN,KIND=JPRB)
    WRITE(JPLUN) ((PCV(JK,JJ,JN),JK=1,NFLEV),JJ=1,NFLEV),3141592
  ENDDO

!                Write GSA set 4 : cov divu

  PRINT*,' writing a set of vert divu/divu covs at T',nsmax
!       INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDEF
!                       1->vert bg covs  2->according to wave n  1->n
  WRITE(JPLUN) NSMAX+1,45,1,2,1
!      IDIM1/2                      IPAR1/2           ICOR1/2
!      nflev/nflev->vert matrices   5/5->divu/divu  1/1->press levels
  WRITE(JPLUN) NFLEV,NFLEV,5,5,1,1
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
!      GSA matrices, one per total wavenumber
  DO JN=0,NSMAX
    WRITE(JPLUN) REAL(JN,KIND=JPRB)
    WRITE(JPLUN) ((PCD(JK,JJ,JN),JK=1,NFLEV),JJ=1,NFLEV),3141592
  ENDDO

  PRINT*,'GSA file written ok.'
  CLOSE(JPLUN)

ELSE
  CALL ABOR1('ERROR IN WGSACOV - UNKNOWN FILE CONFIGURATION')
ENDIF
IF (LHOOK) CALL DR_HOOK('WGSACOV',1,ZHOOK_HANDLE)

END SUBROUTINE WGSACOV
