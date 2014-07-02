SUBROUTINE EWGSABAL(FACT1,SQ,STPS,SDIV,NFLEV,NSMAX,NMSMAX,KSPEC2G,CDFIC,ELON1, &
 & ELAT1,ELON2,ELAT2,ELON0,ELAT0,NDGL,NDLON,NDGUX,NDLUX,KCASES,KSTART,KHOUR)

!     ################################################################

!         Write a GSA file with the balance linear regression coeffs
!       for stabal96 Jb formulation :
!              fact1 = vor->vor horizontal diagonal
!              sdiv = n-set of      divu->divb      vertical operators.
!              stps = n-set of        Pb->(T,lnps)b vertical operators,
!                 and n-set of      divu->(T,lnps)b vertical operators.
!              sq   = n-set of        Pb->qb        vertical operators,
!                     n-set of      divu->qb        vertical operators,
!                 and n-set of (T,lnps)u->qb        vertical operators.

!                                    F. Bouttier ECMWF Oct 96
!                                    L. Berre    ECMWF Mar 98: add humid


!      character*40 cdfic

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: NFLEV,NSMAX,NMSMAX,KSPEC2G
REAL(KIND=JPRB),    INTENT(IN) :: FACT1(KSPEC2G)
REAL(KIND=JPRB),    INTENT(IN) :: SQ(NFLEV  ,3*NFLEV+1,0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN) :: STPS(NFLEV+1,2*NFLEV  ,0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN) :: SDIV(NFLEV,NFLEV,0:NSMAX)
CHARACTER(LEN=*),   INTENT(IN) :: CDFIC
REAL(KIND=JPRB),    INTENT(IN) :: ELON1,ELAT1,ELON2,ELAT2,ELON0,ELAT0
INTEGER(KIND=JPIM), INTENT(IN) :: NDGL,NDLON,NDGUX,NDLUX,KCASES
INTEGER(KIND=JPIM), INTENT(IN) :: KSTART, KHOUR

INTEGER(KIND=JPIM), PARAMETER :: JPLUN=67
CHARACTER(LEN=10) :: CLID
CHARACTER(LEN=70) :: CLCOM
REAL(KIND=JPRB) :: ZPRES(NFLEV+1)
INTEGER(KIND=JPIM) :: JJ,JK,JN

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EWGSABAL',0,ZHOOK_HANDLE)

PRINT*,'====> EWGSABAL'

DO JJ=1,NFLEV+1
  ZPRES(JJ)=REAL(JJ,KIND=JPRB)
ENDDO


!      Write GSA file header

PRINT*,'wgsabal: Writing out balance operators on GSA file ',cdfic
OPEN(JPLUN,FILE=CDFIC,FORM='UNFORMATTED')

CLID='ALADIN98'
PRINT*,' ID=',clid
WRITE(JPLUN) CLID

CLCOM=' Balanced statistcs for a LAM, after L. Berre 1998'
PRINT*,'Comment=',clcom
WRITE(JPLUN) CLCOM

!        WMO centre, YYMMDD date, HHMMSS time, INBSET
!        centre=98->ECMWF
!        centre=85->Meteo-France
WRITE(JPLUN) 85,KSTART,KHOUR*10000,8

!       Write GSA set 1 : model geometry

PRINT*,'wgsabal: writing a set of model geometry'
!        INBMAT, weight, ITYPMAT, ISETDIST,      ILENDEF
!                        0->model geometry
WRITE(JPLUN) 1,KCASES,0,1,0
!       IDIM1/2              IPAR1/2         ICOR1/2
!       1/nspec2->1D arrays  15,4->Pb/vor    0/3=1D spectral array with
!                                            ordering, coord lists are e
WRITE(JPLUN) 1,13,50,0,0,0
WRITE(JPLUN)
WRITE(JPLUN)
!       GSA matrix : 1D matrix with the model geometry
WRITE(JPLUN) ELON1,ELAT1,ELON2,ELAT2,ELON0,ELAT0,                 &
              & NDGL,NDLON,NDGUX,NDLUX,NSMAX,NMSMAX,NFLEV,3141592 

!       Write GSA set 2 : fact1

PRINT*,' writing a set of (1) Pb/vor spectral diagonal ',         &
        & 'at T',NSMAX,' (nspec2=',KSPEC2G,')' 
!        INBMAT, weight, ITYPMAT, ISETDIST,      ILENDEF
!        4->horiz balance         4->subdiags    1->diag offset
WRITE(JPLUN) 2,KCASES,4,4,1
!       IDIM1/2              IPAR1/2         ICOR1/2
!       1/nspec2->1D arrays  15,4->Pb/vor    0/3=1D spectral array with
!                                            ordering, coord lists are e
WRITE(JPLUN) 1,KSPEC2G,15,4,0,3
WRITE(JPLUN)
WRITE(JPLUN)
!       GSA matrix : fact1=over the diagonal
WRITE(JPLUN) REAL(1,KIND=JPRB)
WRITE(JPLUN) (FACT1(JJ),JJ=1,KSPEC2G),3141592

!      Write GSA set 3 : sdiv

PRINT*,' writing a set of vert divb/Pb balance blocks at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        5->vert balance  2->according to wave n  1->n
WRITE(JPLUN) NSMAX+1,KCASES,5,2,1
!       IDIM1/2                      IPAR1/2         ICOR1/2
!       nflev/nflev->vert operators  11/15->divb/Pb  2/2->press levels
WRITE(JPLUN) NFLEV,NFLEV,11,15,1,1
WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
!       GSA matrices, one per total wavenumber
DO JN=0,NSMAX
  WRITE(JPLUN) REAL(JN,KIND=JPRB)
  WRITE(JPLUN) ((SDIV(JJ,JK,JN),JK=1,NFLEV),JJ=1,NFLEV),3141592
ENDDO

!      Write GSA set 4 : stps, Tpsb<-Pb part

PRINT*,' writing a set of vert Tpsb/Pb balance blocks at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        5->vert balance  2->according to wave n  1->n
WRITE(JPLUN) NSMAX+1,KCASES,5,2,1
!       IDIM1/2                      IPAR1/2         ICOR1/2
!      nflev+1/nflev->vert operators  13/15->TPsb/Pb   1/1->press levels
WRITE(JPLUN) NFLEV+1,NFLEV,13,15,1,1
WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV+1)
WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
!       GSA matrices, one per total wavenumber
DO JN=0,NSMAX
  WRITE(JPLUN) REAL(JN,KIND=JPRB)
  WRITE(JPLUN) ((STPS(JJ,JK,JN),JK=1,NFLEV),JJ=1,NFLEV+1),        &
                 & 3141592 
ENDDO

!      Write GSA set 5 : stps, Tpsb<-divu part

PRINT*,' writing a set of vert Tpsb/divu bal blocks at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,            ILENDEF
!                        5->vert balance  2->according to wave n  1->n
WRITE(JPLUN) NSMAX+1,KCASES,5,2,1
!       IDIM1/2                      IPAR1/2         ICOR1/2
!      nflev+1/nflev->vert operators  13/12->TPsb/divu 1/1->press levels
WRITE(JPLUN) NFLEV+1,NFLEV,13,12,1,1
WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV+1)
WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
!       GSA matrices, one per total wavenumber
DO JN=0,NSMAX
  WRITE(JPLUN) REAL(JN,KIND=JPRB)
  WRITE(JPLUN) ((STPS(JJ,NFLEV+JK,JN),JK=1,NFLEV),JJ=1,NFLEV+1),  &
                 & 3141592 
ENDDO



!      Write GSA set 6 : sq, qb<-Pb part

PRINT*,' writing a set of vert qb/Pb balance blocks at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        5->vert balance  2->according to wave n  1->n
WRITE(JPLUN) NSMAX+1,KCASES,5,2,1
!       IDIM1/2                      IPAR1/2         ICOR1/2
!      nflev/nflev->vert operators  16/15->qb/Pb   1/1->press levels
WRITE(JPLUN) NFLEV,NFLEV,16,15,1,1
WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
!       GSA matrices, one per total wavenumber
DO JN=0,NSMAX
  WRITE(JPLUN) REAL(JN,KIND=JPRB)
  WRITE(JPLUN) ((SQ(JJ,JK,JN),JK=1,NFLEV),JJ=1,NFLEV),            &
                 & 3141592 
ENDDO


!      Write GSA set 7 : sq, qb<-divu part

PRINT*,' writing a set of vert qb/divu balance blocks at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        5->vert balance  2->according to wave n  1->n
WRITE(JPLUN) NSMAX+1,KCASES,5,2,1
!       IDIM1/2                      IPAR1/2         ICOR1/2
!      nflev/nflev->vert operators  16/12->qb/divu   1/1->press levels
WRITE(JPLUN) NFLEV,NFLEV,16,12,1,1
WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
!       GSA matrices, one per total wavenumber
DO JN=0,NSMAX
  WRITE(JPLUN) REAL(JN,KIND=JPRB)
  WRITE(JPLUN) ((SQ(JJ,NFLEV+JK,JN),JK=1,NFLEV),JJ=1,NFLEV),      &
                 & 3141592 
ENDDO


!      Write GSA set 8 : sq, qb<-Tpsu part

PRINT*,' writing a set of vert qb/Tpsu balance blocks at T',nsmax
!        INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDE
!                        5->vert balance  2->according to wave n  1->n
WRITE(JPLUN) NSMAX+1,KCASES,5,2,1
!       IDIM1/2                      IPAR1/2         ICOR1/2
!      nflev/nflev+1->vert operators  16/14->qb/Tpsu   1/1->press levels
WRITE(JPLUN) NFLEV,NFLEV+1,16,14,1,1
WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV+1)
!       GSA matrices, one per total wavenumber
DO JN=0,NSMAX
  WRITE(JPLUN) REAL(JN,KIND=JPRB)
  WRITE(JPLUN) ((SQ(JJ,2*NFLEV+JK,JN),JK=1,NFLEV+1),JJ=1,NFLEV),  &
                 & 3141592 
ENDDO


CLOSE(JPLUN)

PRINT*,'wgsabal: GSA file written ok.'

IF (LHOOK) CALL DR_HOOK('EWGSABAL',1,ZHOOK_HANDLE)

END SUBROUTINE EWGSABAL
