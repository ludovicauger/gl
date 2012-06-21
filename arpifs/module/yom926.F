      MODULE YOM926

      IMPLICIT NONE

!-----------------------------------------------------------------------------

!     NJOB     ...   Job number of the configuration
!     NSEGM    ...   Length of horizontal segment for APACHE
!                    in order to avoid memory problems. It must be
!                    less than NDLON*NDGL in the output geometry
!     NCLIMA   ...   key: 1 --- Climatology is used to improve the
!                               interpolation of surface variables
!                         0 --- Climatology is not used
!     NOROG    ...   key: options for orography: 0 --- set up by 923
!                                                1 --- interpolated
!                                                2 --- read outside
!     NDOM     ...   key: options for the domain:
!                        -1 --- C+I+E but no spectral fit (923 only)
!                         0 --- C+I   and no spectral fit (ctverylka)
!                         1 --- Aladin standard (default)
!                    *** it is not relevant for 926 global
!     CFNORO  ...   Name of the file for imposed orography, if necess.
!     RCORD    ...   Critical orography difference between file and
!                    climatological file
!     WSMAX2  ...   Maximum value of susrface soil moisture for output
!     WDMAX2  ...   Maximum value of deep     soil moisture    -"-
!     WCMAX2  ...   Maximum value of "clim"   soil moisture    -"-
!     LSPCH   ...   key: .TRUE. : specific humidity interpolated
!                         .FALSE.: relative       -"-
!     LNEIG1  ...   key: for thermodynamics of input
!     LNEIG2  ...   key: for thermodynamics of output
!     LANISO  ...   key: .TRUE. : non-dummy s.g.s. orog. anis. features
!                         .FALSE.: dummy s.g.s. orog. anis. features
!     CIDEN   ...   File identificator
!     LTPREC  ...   key: option for precipitation interpolation


      CHARACTER*16 CFNORO 
      CHARACTER*8 CIDEN 

      INTEGER NJOB 
      INTEGER NSEGM 
      INTEGER NCLIMA 
      INTEGER NOROG 
      INTEGER NDOM 
      REAL RCORD 
      REAL WSMAX2 
      REAL WDMAX2 
      REAL WCMAX2 
      LOGICAL LSPCH 
      LOGICAL LNEIG1 
      LOGICAL LNEIG2 
      LOGICAL LANISO 
      LOGICAL LTPREC 

!-----------------------------------------------------------------------------
      END MODULE YOM926
