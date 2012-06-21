INTERFACE
SUBROUTINE ARO_MNHDUST(KLON,KLEV,NSV &
       ,PSVT       & !I [moments/molec_{air}] Transported moments of dust
       ,PZZ        & !I [m] height of layers
       ,PPABST     & ! Pressure
       ,PTHT       & ! Potential temperature
       ,PRHODREF   & !I [kg/m3] density of air
       ,PPIZA_WVL  & !O [-] single scattering albedo of dust layer for all SW wavelengths
       ,PCGA_WVL   & !O [-] assymetry factor for dust layer for all SW wavelengths
       ,PTAUREL_WVL& !O [-] opt.depth/opt.depth(550) for dust layer for all SW wvl 
       ,KSWB       & !I [nbr] number of shortwave bands
       ,PDT        & !I time step in s
       ,KTCOUNT    & ! number of time step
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



USE PARKIND1  ,ONLY : JPIM,JPRB


    IMPLICIT NONE
    
    !INPUT
    INTEGER(KIND=JPIM),   INTENT(IN)   :: KLON     !NPROMA under CPG
    INTEGER(KIND=JPIM),   INTENT(IN)   :: KLEV     !Number of vertical levels
    INTEGER(KIND=JPIM),   INTENT(IN)   :: NSV     ! Number of passive scalar

    REAL(KIND=JPRB), DIMENSION(KLON,1,KLEV+2,NSV),INTENT(INOUT)   :: PSVT       !I [moments/molec_{air}] transported moments of dust
    REAL(KIND=JPRB), DIMENSION(KLON,1,KLEV+2),INTENT(IN)        :: PZZ        !I [m] height of layers
    REAL(KIND=JPRB), DIMENSION(KLON,1,KLEV+2),INTENT(IN)        :: PRHODREF   !I [kg/m3] density of air
    REAL(KIND=JPRB), DIMENSION(KLON,1,KLEV+2),INTENT(IN)        :: PTHT       !I [K] potentiel temperature
    REAL(KIND=JPRB), DIMENSION(KLON,1,KLEV+2),INTENT(IN)        :: PPABST     !I [Pa] pressure
    REAL(KIND=JPRB),                  INTENT(IN)        :: PDT        !I  time step
    INTEGER(KIND=JPIM), INTENT(IN)                      :: KSWB       !I [nbr] number of shortwave wavelengths
    INTEGER(KIND=JPIM), INTENT(IN)                      :: KTCOUNT    !I  number of time step

    !OUTPUT
    REAL(KIND=JPRB), DIMENSION(KLON,1,KLEV+2),INTENT(OUT)     :: PPIZA_WVL   !O [-] single scattering albedo of dust layer for all SW wavelengths
    REAL(KIND=JPRB), DIMENSION(KLON,1,KLEV+2),INTENT(OUT)     :: PCGA_WVL    !O [-] assymetry factor for dust layer for all SW wavelengths
    REAL(KIND=JPRB), DIMENSION(KLON,1,KLEV+2),INTENT(OUT)     :: PTAUREL_WVL !O [-] opt.depth/opt.depth(550) for dust layer for all SW wvl 

END SUBROUTINE ARO_MNHDUST
END INTERFACE
