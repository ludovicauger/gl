SUBROUTINE WGSABAL(FACT1,FACT2,STPS,SDIV,NFLEV,NSMAX,NSPEC2,CDFIC,KSTART,KHOUR)

!        Write a GSA file with the balance linear regression coeffs
!      for stabal96 Jb formulation :
!             fact1,fact2 = 2 vor->vor horizontal subdiagonals
!             sdiv = n-set of divu->divb vertical operators
!             stps = n-set of (T,lnps)u->(T,lnps)b vertical operators
!                     and n-set of divu->(T,lnps)b vertical operators

!                                   F. Bouttier ECMWF Oct 96

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: NFLEV,NSMAX,NSPEC2
REAL(KIND=JPRB),    INTENT(IN) :: FACT1(NSPEC2),FACT2(NSPEC2)
REAL(KIND=JPRB),    INTENT(IN) :: STPS(NFLEV+1,2*NFLEV,0:NSMAX)
REAL(KIND=JPRB),    INTENT(IN) :: SDIV(NFLEV,NFLEV,0:NSMAX)
CHARACTER(LEN=*),   INTENT(IN) :: CDFIC
INTEGER(KIND=JPIM), INTENT(IN) :: KSTART, KHOUR

INTEGER(KIND=JPIM), PARAMETER :: JPLUN=67
INTEGER(KIND=JPIM) :: JJ, JN, JK
CHARACTER(LEN=10) :: CLID
CHARACTER(LEN=70) :: CLCOM
REAL(KIND=JPRB) :: ZZZ
REAL(KIND=JPRB) :: ZPRES(NFLEV+1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('WGSABAL',0,ZHOOK_HANDLE)

DO JJ=1,NFLEV+1
  ZPRES(JJ)=REAL(JJ,KIND=JPRB)
ENDDO


!     Write GSA file header

PRINT*,'Writing out balance operators on GSA file ',cdfic
OPEN(JPLUN,FILE=CDFIC,FORM='UNFORMATTED')
CLID='STABAL96'
PRINT*,' ID=',clid
WRITE(JPLUN) CLID
CLCOM=' cy19t1 balance redone by J.N. Thepaut (chaine radiance)'
PRINT*,'Comment=',clcom
WRITE(JPLUN) CLCOM
!       WMO centre, YYMMDD date, HHMMSS time, INBSET
!       centre=98->ECMWF
!       centre=85->MF
WRITE(JPLUN) 85,KSTART,KHOUR*10000,4

!      Write GSA set 1 : fact1,fact2

PRINT*,' writing a set of 2 Pb/vor spectral subdiagonals at T',NSMAX,' (NSPEC2=',NSPEC2,')'
!       INBMAT, weight, ITYPMAT, ISETDIST,      ILENDEF
!       4->horiz balance         4->subdiags    1->diag offset
WRITE(JPLUN) 2,45,4,4,1
!      IDIM1/2              IPAR1/2         ICOR1/2
!      1/nspec2->1D arrays  15,4->Pb/vor    0/3=1D spectral array with IFS
!                                           ordering, coord lists are empty
WRITE(JPLUN) 1,NSPEC2,15,4,0,3
WRITE(JPLUN)
WRITE(JPLUN)
!      GSA matrix : fact1=over the diagonal
WRITE(JPLUN) 1._JPRB
WRITE(JPLUN) (FACT1(JJ),JJ=1,NSPEC2),3141592
!      GSA matrix : fact2=below the diagonal
WRITE(JPLUN) -1._JPRB
WRITE(JPLUN) (FACT2(JJ),JJ=1,NSPEC2),3141592

!     Write GSA set 2 : sdiv

PRINT*,' writing a set of vert divb/Pb balance blocks at T',nsmax
!       INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDEF
!                       5->vert balance  2->according to wave n  1->n
WRITE(JPLUN) NSMAX+1,45,5,2,1
!      IDIM1/2                      IPAR1/2         ICOR1/2
!      nflev/nflev->vert operators  11/15->divb/Pb  2/2->press levels
WRITE(JPLUN) NFLEV,NFLEV,11,15,1,1
WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
!      GSA matrices, one per total wavenumber
DO JN=0,NSMAX
  WRITE(JPLUN) REAL(JN,KIND=JPRB)
  WRITE(JPLUN) ((SDIV(JJ,JK,JN),JK=1,NFLEV),JJ=1,NFLEV),3141592
ENDDO

!     Write GSA set 3 : stps, Tpsb<-Pb part

PRINT*,' writing a set of vert Tpsb/Pb balance blocks at T',nsmax
!       INBMAT, weight, ITYPMAT,         ISETDIST,               ILENDEF
!                       5->vert balance  2->according to wave n  1->n
WRITE(JPLUN) NSMAX+1,45,5,2,1
!      IDIM1/2                      IPAR1/2         ICOR1/2
!     nflev+1/nflev->vert operators  13/15->TPs/Pb   1/1->press levels
WRITE(JPLUN) NFLEV+1,NFLEV,13,15,1,1
WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV+1)
WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
!      GSA matrices, one per total wavenumber
DO JN=0,NSMAX
  WRITE(JPLUN) REAL(JN,KIND=JPRB)
  WRITE(JPLUN) ((STPS(JJ,JK,JN),JK=1,NFLEV),JJ=1,NFLEV+1),3141592
ENDDO

!     Write GSA set 4 : stps, Tpsb<-divu part

PRINT*,' writing a set of vert Tpsb/divu bal blocks at T',nsmax
!       INBMAT, weight, ITYPMAT,         ISETDIST,            ILENDEF
!                       5->vert balance  2->according to wave n  1->n
WRITE(JPLUN) NSMAX+1,45,5,2,1
!      IDIM1/2                      IPAR1/2         ICOR1/2
!     nflev+1/nflev->vert operators  13/12->TPs/divu 1/1->press levels
WRITE(JPLUN) NFLEV+1,NFLEV,13,12,1,1
WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV+1)
WRITE(JPLUN) (ZPRES(JJ),JJ=1,NFLEV)
!      GSA matrices, one per total wavenumber
DO JN=0,NSMAX
  WRITE(JPLUN) REAL(JN,KIND=JPRB)
  WRITE(JPLUN) ((STPS(JJ,NFLEV+JK,JN),JK=1,NFLEV),JJ=1,NFLEV+1),3141592
ENDDO
CLOSE(JPLUN)
PRINT*,' GSA file written ok.'
IF (LHOOK) CALL DR_HOOK('WGSABAL',1,ZHOOK_HANDLE)

END SUBROUTINE WGSABAL
