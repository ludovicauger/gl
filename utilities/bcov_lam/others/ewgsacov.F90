SUBROUTINE EWGSACOV(PCV,PCD,PCT,PCQ,NFLEV,NSMAX,NMSMAX,            &
                    & CDFIC,CDTYP,                                   &
                    & ELON1,ELAT1,ELON2,ELAT2,ELON0,ELAT0,           &
                    & NDGL,NDLON,NDGUX,NDLUX,JPDAYS,KSTART,KHOUR) 
!     #######################################################
!
!          Write sets of vertical covariances in STABAL96 or NONSEP93
!          style (depending on cdtyp argument)
!
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KSTART, KHOUR
REAL(KIND=JPRB) :: ELON1,ELAT1,ELON2,ELAT2,ELON0,ELAT0
INTEGER(KIND=JPIM) :: NMSMAX,NSMAX,NDGL,NDLON,NDGUX,NDLUX,NFLEV,JPDAYS

INTEGER(KIND=JPIM), PARAMETER :: JPLUN=67
CHARACTER(LEN=*) :: CDFIC,CDTYP
REAL(KIND=JPRB) :: PCV(NFLEV,NFLEV,0:NSMAX)
REAL(KIND=JPRB) :: PCD(NFLEV,NFLEV,0:NSMAX)
REAL(KIND=JPRB) :: PCQ(NFLEV,NFLEV,0:NSMAX)
REAL(KIND=JPRB) :: PCT(NFLEV+1,NFLEV+1,0:NSMAX)
CHARACTER(LEN=10) :: CLID
CHARACTER(LEN=70) :: CLCOM
REAL(KIND=JPRB) :: ZPRES(NFLEV+1)
INTEGER(KIND=JPIM) :: JJ,JK,JN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('EWGSACOV',0,ZHOOK_HANDLE)
DO JJ=1,NFLEV+1
  ZPRES(JJ)=REAL(JJ,KIND=JPRB)
ENDDO
!
!     ---------------------------------------------------------
PRINT*,'====> EWGSACOV'
!
!           1. Write GSA file for Jb, ALADIN98 version
!
IF (CDTYP=='ALADIN98') THEN
!
!                Write GSA file header
!
  PRINT*,'ewgsacov: Writing out ALADIN98 vertical covariances ',   &
          & 'on GSA file ',CDFIC 
  OPEN(JPLUN,FILE=CDFIC,FORM='UNFORMATTED')

  CLID='ALADIN98'
  PRINT*,' ID=',clid
  WRITE(JPLUN) CLID

  CLCOM=' Balanced statistcs for a LAM, after L. Berre 1998'
  PRINT*,' Comment=',clcom
  WRITE(JPLUN) CLCOM

!        WMO centre, YYMMDD date, HHMMSS time, INBSET
!        centre=98->ECMWF
!        centre=85->Meteo-France
  WRITE(JPLUN) 85,KSTART,KHOUR*10000,5
!
!       Write GSA set 1 : model geometry
!
PRINT*,'ewgsacov:  writing a set of model geometry'
!        INBMAT, weight, ITYPMAT, ISETDIST,      ILENDEF
!                        0->model geometry
WRITE(JPLUN) 1,JPDAYS,0,1,0
!       IDIM1/2              IPAR1/2         ICOR1/2
!       1/nspec2->1D arrays  15,4->Pb/vor    0/3=1D spectral array with
!                                            ordering, coord lists are e
WRITE(JPLUN) 1,13,50,0,0,0
WRITE(JPLUN)
WRITE(JPLUN)
!       GSA matrix : 1D matrix with the model geometry
WRITE(JPLUN) ELON1,ELAT1,ELON2,ELAT2,ELON0,ELAT0,                 &
              & NDGL,NDLON,NDGUX,NDLUX,NSMAX,NMSMAX,NFLEV,3141592 
!
!                 Write GSA set 2 : cov vor
!
  PRINT*,' writing a set of vert vor/vor covs at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        1->vert bg covs  2->according to wave n  1->n
  WRITE(JPLUN) NSMAX+1,45,1,2,1
!       IDIM1/2                      IPAR1/2         ICOR1/2
!       nflev/nflev->vert matrices   4/4->vor/vor    1/1->press levels
  WRITE(JPLUN) NFLEV,NFLEV,4,4,1,1
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
!       GSA matrices, one per total wavenumber
  DO JN=0,NSMAX
    WRITE(JPLUN) REAL(JN,KIND=JPRB)
    WRITE(JPLUN) ((PCV(JK,JJ,JN),JK=1,NFLEV),JJ=1,NFLEV),3141592
  ENDDO
!
!                 Write GSA set 3 : cov divu
!
  PRINT*,' writing a set of vert divu/divu covs at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        1->vert bg covs  2->according to wave n  1->n
  WRITE(JPLUN) NSMAX+1,45,1,2,1
!       IDIM1/2                      IPAR1/2           ICOR1/2
!       nflev/nflev->vert matrices   12/12->divu/divu  1/1->press levels
  WRITE(JPLUN) NFLEV,NFLEV,12,12,1,1
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
!       GSA matrices, one per total wavenumber
  DO JN=0,NSMAX
    WRITE(JPLUN) REAL(JN,KIND=JPRB)
    WRITE(JPLUN) ((PCD(JK,JJ,JN),JK=1,NFLEV),JJ=1,NFLEV),3141592
  ENDDO
!
!                 Write GSA set 4 : cov Tpsu
!
  PRINT*,' writing a set of vert Tpsu/Tpsu covs at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        1->vert bg covs  2->according to wave n  1->n
  WRITE(JPLUN) NSMAX+1,45,1,2,1
!       IDIM1/2                      IPAR1/2           ICOR1/2
!      nflev+1/nflev+1->vert matrices   14/14->Tpsu/Tpsu  1/1->press lev
  WRITE(JPLUN) NFLEV+1,NFLEV+1,14,14,1,1
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV+1)
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV+1)
!       GSA matrices, one per total wavenumber
  DO JN=0,NSMAX
    WRITE(JPLUN) REAL(JN,KIND=JPRB)
  WRITE(JPLUN) ((PCT(JK,JJ,JN),JK=1,NFLEV+1),JJ=1,NFLEV+1),3141592
  ENDDO
!
!                  Write GSA set 5 : cov qu
!
  PRINT*,' writing a set of vert qu/qu covs at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        1->vert bg covs  2->according to wave n  1->n
  WRITE(JPLUN) NSMAX+1,45,1,2,1
!       IDIM1/2                      IPAR1/2           ICOR1/2
!       nflev/nflev->vert matrices   17/17->qu,qu          1/1->press le
  WRITE(JPLUN) NFLEV,NFLEV,17,17,1,1
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
!       GSA matrices, one per total wavenumber
  DO JN=0,NSMAX
    WRITE(JPLUN) REAL(JN,KIND=JPRB)
    WRITE(JPLUN) ((PCQ(JK,JJ,JN),JK=1,NFLEV),JJ=1,NFLEV),3141592
  ENDDO
!
  PRINT*,'ewgsacov: GSA file written ok.'
  CLOSE(JPLUN)
!
!     ---------------------------------------------------------
!
!              2. Write GSA file for Jb, NONSEP93 version
!
!          Note : only the first 2 sets are used by Jb.
!           the other one (NONSEP93) is left for diagnostic purposes, e.g.
!           to evaluate the unexplained variance in the multivariate formulation
!           or to evaluate auto-covariances of full variables.
!
ELSEIF (CDTYP=='NONSEP93') THEN
!
!                Write GSA file header
!
  PRINT*,'ewgsacov: Writing out nonsep93 vertical covariances ',   &
          & 'on GSA file ',CDFIC 
  OPEN(JPLUN,FILE=CDFIC,FORM='UNFORMATTED')
  CLID='NONSEP93'
  PRINT*,' ID=',clid
  WRITE(JPLUN) CLID
  CLCOM='nonsep93 covariances redone by F.Bouttier, exp571'
  PRINT*,' Comment=',clcom
  WRITE(JPLUN) CLCOM
!        WMO centre, YYMMDD date, HHMMSS time, INBSET
!        centre=98->ECMWF
  WRITE(JPLUN) 98,KSTART,KHOUR*10000,4
!
!                 Write GSA set 1 : cov Tps
!
  PRINT*,' writing a set of vert Tps/Tps total covs at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        1->vert bg covs  2->according to wave n  1->n
  WRITE(JPLUN) NSMAX+1,45,1,2,1
!       IDIM1/2                      IPAR1/2           ICOR1/2
!      nflev+/nflev+->vert matrices   2/2->Tps/Tps      1/1->press level
  WRITE(JPLUN) NFLEV+1,NFLEV+1,2,2,1,1
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV+1)
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV+1)
!       GSA matrices, one per total wavenumber
  DO JN=0,NSMAX
    WRITE(JPLUN) REAL(JN,KIND=JPRB)
  WRITE(JPLUN) ((PCT(JK,JJ,JN),JK=1,NFLEV+1),JJ=1,NFLEV+1),3141592
  ENDDO
!
!                  Write GSA set 2 : cov q
!
  PRINT*,' writing a set of vert q/q covs at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        1->vert bg covs  2->according to wave n  1->n
  WRITE(JPLUN) NSMAX+1,45,1,2,1
!       IDIM1/2                      IPAR1/2           ICOR1/2
!       nflev/nflev->vert matrices   3/3->q,q          1/1->press levels
  WRITE(JPLUN) NFLEV,NFLEV,3,3,1,1
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
!       GSA matrices, one per total wavenumber
  DO JN=0,NSMAX
    WRITE(JPLUN) REAL(JN,KIND=JPRB)
    WRITE(JPLUN) ((PCQ(JK,JJ,JN),JK=1,NFLEV),JJ=1,NFLEV),3141592
  ENDDO
!
!                 Write GSA set 3 : cov vor
!
  PRINT*,' writing a set of vert vor/vor covs at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        1->vert bg covs  2->according to wave n  1->n
  WRITE(JPLUN) NSMAX+1,45,1,2,1
!       IDIM1/2                      IPAR1/2         ICOR1/2
!       nflev/nflev->vert matrices   4/4->vor/vor    1/1->press levels
  WRITE(JPLUN) NFLEV,NFLEV,4,4,1,1
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
!       GSA matrices, one per total wavenumber
  DO JN=0,NSMAX
    WRITE(JPLUN) REAL(JN,KIND=JPRB)
    WRITE(JPLUN) ((PCV(JK,JJ,JN),JK=1,NFLEV),JJ=1,NFLEV),3141592
  ENDDO
!
!                 Write GSA set 4 : cov div
!
  PRINT*,' writing a set of vert divu/divu covs at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        1->vert bg covs  2->according to wave n  1->n
  WRITE(JPLUN) NSMAX+1,45,1,2,1
!       IDIM1/2                      IPAR1/2           ICOR1/2
!       nflev/nflev->vert matrices   5/5->div/div  1/1->press levels
  WRITE(JPLUN) NFLEV,NFLEV,5,5,1,1
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
  WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
!       GSA matrices, one per total wavenumber
  DO JN=0,NSMAX
    WRITE(JPLUN) REAL(JN,KIND=JPRB)
    WRITE(JPLUN) ((PCD(JK,JJ,JN),JK=1,NFLEV),JJ=1,NFLEV),3141592
  ENDDO
!
  PRINT*,'ewgsacov: GSA file written ok.'
  CLOSE(JPLUN)
!
ELSE
  CALL ABOR1('ERROR IN EWGSACOV - UNKNOWN FILE CONFIGURATION')
ENDIF
IF (LHOOK) CALL DR_HOOK('EWGSACOV',1,ZHOOK_HANDLE)
END SUBROUTINE EWGSACOV
