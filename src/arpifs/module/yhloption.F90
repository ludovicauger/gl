module yhloption

!  Initialize basic logical switches for using HIRLAM physics.

use parkind1, only :  jpim

implicit none

save


!     ------------------------------------------------------------
!        LHL          : CLE ACTIVANT LA PHYSIQUE HIRLAM
!                     : KEY ACTIVATING THE HIRLAM PHYSICS
!
!        LHLTEND      : CLE ACTIVANT HIRLAM TENDANCE ACCUMULATION 
!                       POUR LES PROCESSES RADIATIVE, TURBULENCE ET 
!                       CONDENSATION/CONVECTION AU LIEU DE ACCUMULA-
!                       ION DE FLUX.
!                       KEY ACTIVATING ACCULATION OF TENDENCIES 
!                       FOR THE PROCESSES OF RADIATION, TURBULENCE,
!                       AND CONDENSATION/CONVECTION.
!                        
!        HLPRT        : KEY ACTIVATING HIRLAM DIAGNOSTIC PRINTING
!
!        JSCHEME      : PARAMETER DESCRIBING THE MAXIMUM NUMBER 
!                       OF DIFFERENT HIRLAM PHYSICAL PROCESSES 
!                       WHICH MAY BE IMPLEMENTED.
! 
!        HLOPTION     : INTEGER ARRAY DESCRIBING CHOICES FOR 
!                       PARAMETERIZATION SCHEMES. THE NUMBER OF
!                       POSSIBLE PROCESSES EACH OF WHICH MAY 
!                       BE DESCRIBED BY SOME PARAMETERIZATION 
!                       ARE GIVEN BY THE PARAMETER DIMENSION 
!                       JSCHEME.         
!                  
!       *               GROUPE DES INDICES DE CALCUL.

logical                        :: lhl
logical                        :: lhltend
integer(kind=jpim)             :: hlprt
integer(kind=jpim), parameter  :: jscheme = 20
integer(kind=jpim)             :: hloption(1:jscheme)

end module yhloption
