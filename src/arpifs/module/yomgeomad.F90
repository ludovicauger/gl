MODULE YOMGEOMAD

USE YOMCSGEOM , ONLY : TCSGEOM 
USE YOMGSGEOM , ONLY : TGSGEOM 

IMPLICIT NONE

SAVE

! YRCSGEOMAD and YRCSGEOMAD_NB are required for LSLADREP=T adjoint
! note that the blocked structure YRCSGEOMAD will be initialised to point into 
! the non-blocked structure YRCSGEOMAD_NB
TYPE(TCSGEOM), POINTER :: YRCSGEOMAD(:) => NULL()
TYPE(TCSGEOM), POINTER :: YRCSGEOMAD_NB => NULL()

! YRGSGEOMAD and YRGSGEOMAD_NB are required for LSLADREP=T adjoint
! note that the blocked structure YRGSGEOMAD will be initialised to point into 
! the non-blocked structure YRGSGEOMAD_NB
TYPE(TGSGEOM), POINTER :: YRGSGEOMAD(:) => NULL()
TYPE(TGSGEOM), POINTER :: YRGSGEOMAD_NB => NULL()

END MODULE YOMGEOMAD
