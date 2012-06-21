INTERFACE
SUBROUTINE ARO_MNHDUST(     &
       PSVT                   & !I [moments/molec_{air}] Transported moments of dust
       ,PZZ                   & !I [m] height of layers
       ,PRHODREF              & !I [kg/m3] density of air
       ,PPIZA_WVL             & !O [-] single scattering albedo of dust layer for all SW wavelengths
       ,PCGA_WVL              & !O [-] assymetry factor for dust layer for all SW wavelengths
       ,PTAUREL_WVL           & !O [-] opt.depth/opt.depth(550) for dust layer for all SW wvl 
       ,KSWB                  & !I [nbr] number of shortwave bands
       )

!
!*** *ARO_MNHDUST*
!
!    PURPOSE
!    -------

!     Interface routine for initialisation of dust optical properties
!     before radiation scheme call  
  
!     AUTHOR.
!     -------
!      Y. Seity (CNRM/GMAP)
!      10-10-05

!    MODIFICATIONS
!    -------------
!    Original 10/10/05
!
!    EXTERNAL
!     -------



USE MODE_DUSTOPT, ONLY: DUSTOPT_GET
USE PARKIND1  ,ONLY : JPIM,JPRB


    IMPLICIT NONE
    
    !INPUT
    REAL(KIND=JPRB), DIMENSION(:,:,:,:),INTENT(IN)      :: PSVT       !I [moments/molec_{air}] transported moments of dust
    REAL(KIND=JPRB), DIMENSION(:,:,:),INTENT(IN)        :: PZZ        !I [m] height of layers
    REAL(KIND=JPRB), DIMENSION(:,:,:),INTENT(IN)        :: PRHODREF   !I [kg/m3] density of air
    INTEGER(KIND=JPIM), INTENT(IN)                      :: KSWB       !I [nbr] number of shortwave wavelengths

    !OUTPUT
    REAL(KIND=JPRB), DIMENSION(:,:,:),INTENT(OUT)     :: PPIZA_WVL   !O [-] single scattering albedo of dust layer for all SW wavelengths
    REAL(KIND=JPRB), DIMENSION(:,:,:),INTENT(OUT)     :: PCGA_WVL    !O [-] assymetry factor for dust layer for all SW wavelengths
    REAL(KIND=JPRB), DIMENSION(:,:,:),INTENT(OUT)     :: PTAUREL_WVL !O [-] opt.depth/opt.depth(550) for dust layer for all SW wvl 

END SUBROUTINE ARO_MNHDUST
END INTERFACE
