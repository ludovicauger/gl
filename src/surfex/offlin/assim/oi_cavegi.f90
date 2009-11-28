SUBROUTINE OI_CAVEGI(VGAT1,VGAT2,VGAT3,VGBT1,VGBT2,VGBT3,VGCT1,VGCT2,       &
&                    VGAH1,VGAH2,VGAH3,VGBH1,VGBH2,VGBH3,VGCH1,VGCH2,       &
&                    SIGHP1,SIGT2MR,SIGH2MR,SIGT2MO,SIGH2MO,SIGT2MP,SIGHP2, &
&                    LSGOBS,NLISSEW,ADWR) 
!****-------------------------------------------------------------------


IMPLICIT NONE

INTEGER :: J, NLISSEW 
 
REAL :: ZEPS, ADWR
REAL :: ZSAB, ZARG
REAL :: GWFC,EWFC,GWWILT,EWWILT

REAL :: SIGHP1,SIGT2MR,SIGH2MR,SIGT2MO,SIGH2MO

REAL ,INTENT(OUT) :: VGAT1(24),VGAT2(24),VGAT3(24)
REAL ,INTENT(OUT) :: VGBT1(24),VGBT2(24),VGBT3(24)
REAL ,INTENT(OUT) :: VGCT1(24),VGCT2(24)
REAL ,INTENT(OUT) :: VGAH1(24),VGAH2(24),VGAH3(24)
REAL ,INTENT(OUT) :: VGBH1(24),VGBH2(24),VGBH3(24)
REAL ,INTENT(OUT) :: VGCH1(24),VGCH2(24)
REAL ,INTENT(OUT) :: SIGT2MP(24),SIGHP2(24)

LOGICAL :: LSGOBS

!**---------------------------------------------------------------------
!**  1. Initialisation des polynomes bruts et des champs de reference.
!**     -------------------------------------------------------------

! lecture des coefficients polynomiaux

DO J=1,24
  READ(61,'(6X,8F10.4)') VGAT1(J),VGAT2(J),VGAT3(J),&
   & VGBT1(J),VGBT2(J),VGBT3(J),&
   & VGCT1(J),VGCT2(J)  
ENDDO

DO J=1,24
  READ(61,'(6X,8F10.4)') VGAH1(J),VGAH2(J),VGAH3(J),&
   & VGBH1(J),VGBH2(J),VGBH3(J),&
   & VGCH1(J),VGCH2(J)  
ENDDO
!
! ecarts-type d'erreur de prevision
!
SIGHP1= 15.E-2

DO J = 1,24   
  SIGT2MP(J)= MAX(.3 , 2.7*(1.0 - ((REAL(J)-15.)/9.)**2))   
  SIGHP2(J)= (REAL(J)*2.0/3. - 15.)*1.E-2
ENDDO

! ecarts-type d'erreur d'observation de reference
SIGT2MR = 1.0
SIGH2MR = 10.E-2

! constantes pour le limon (reference)
ZSAB = 43.
ZARG = 18.
GWFC = 89.0467E-3
EWFC = 0.35
GWWILT = 37.1342E-3
EWWILT = 0.5
!
ADWR = GWFC*(ZARG**EWFC) - GWWILT*(ZARG**EWWILT)
!
!**---------------------------------------------------------------------
!**  3. Initialisation des variables internes.
!**     -------------------------------------

ZEPS   = 1.E-13
LSGOBS = SIGT2MO > 0.0 .AND. SIGH2MO > 0.0 .AND.&
 & (ABS(SIGH2MO-SIGH2MR) > ZEPS .OR. ABS(SIGT2MO-SIGT2MR) > ZEPS)  
NLISSEW= 0

!**---------------------------------------------------------------------
END SUBROUTINE OI_CAVEGI


