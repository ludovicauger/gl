      MODULE YOMSPTC

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!   Name of spectral arrays containing transmission coefficients and dimension:


!     - Clear-sky parallel/diffuse reflectivity on layers (code 'RAB3C').
!       Equivalent coefficients from bottom to given layer.

!     SPRAB3C(NFLSUR,NTCPEC2)

!     - Clear-sky diffuse transmissivity on layers (code 'RAB4C').
!       Equivalent coefficients from bottom to given layer.

!     SPRAB4C(NFLSUR,NTCPEC2)

!     - Clear-sky diffuse reflectivity on layers (code 'RAB6C').
!       Equivalent coefficients from bottom to given layer.

!     SPRAB6C(NFLSUR,NTCPEC2)

!     - Cloudy parallel/diffuse reflectivity on layers (code 'RAB3N').
!       Equivalent coefficients from bottom to given layer.

!     SPRAB3N(NFLSUR,NTCPEC2)

!     - Cloudy diffuse transmissivity on layers (code 'RAB4N').
!       Equivalent coefficients from bottom to given layer.

!     SPRAB4N(NFLSUR,NTCPEC2)

!     - Cloudy diffuse reflectivity on layers (code 'RAB6N').
!       Equivalent coefficients from bottom to given layer.

!     SPRAB6N(NFLSUR,NTCPEC2)

!     - Clear-sky parallel transmissivity on layers (code 'RAT1C').
!       Equivalent coefficients from top to given layer.

!     SPRAT1C(NFLSUR,NTCPEC2)

!     - Clear-sky parallel/diffuse transmissivity on layers (code 'RAT2C').
!       Equivalent coefficients from top to given layer.

!     SPRAT2C(NFLSUR,NTCPEC2)

!     - Clear-sky parallel/diffuse reflectivity on layers (code 'RAT3C').
!       Equivalent coefficients from top to given layer.

!     SPRAT3C(NFLSUR,NTCPEC2)

!     - Clear-sky diffuse transmissivity on layers (code 'RAT4C').
!       Equivalent coefficients from top to given layer.

!     SPRAT4C(NFLSUR,NTCPEC2)

!     - Clear-sky diffuse reflectivity on layers (code 'RAT5C').
!       Equivalent coefficients from top to given layer.

!     SPRAT5C(NFLSUR,NTCPEC2)

!     - Cloudy parallel transmissivity on layers (code 'RAT1N').
!       Equivalent coefficients from top to given layer.

!     SPRAT1N(NFLSUR,NTCPEC2)

!     - Cloudy parallel/diffuse transmissivity on layers (code 'RAT2N').
!       Equivalent coefficients from top to given layer.

!     SPRAT2N(NFLSUR,NTCPEC2)

!     - Cloudy parallel/diffuse reflectivity on layers (code 'RAT3N').
!       Equivalent coefficients from top to given layer.

!     SPRAT3N(NFLSUR,NTCPEC2)

!     - Cloudy diffuse transmissivity on layers (code 'RAT4N').
!       Equivalent coefficients from top to given layer.

!     SPRAT4N(NFLSUR,NTCPEC2)

!     - Cloudy diffuse reflectivity on layers (code 'RAT5N').
!       Equivalent coefficients from top to given layer.

!     SPRAT5N(NFLSUR,NTCPEC2)

!     - Correction for cloudiness for thermal radiation (code 'COR').

!     SPCOR(NFLSUR,NTCPEC2)

!     - Transmission coefficients matrix for thermal radiation
!       for clear sky (code 'AC').

!     SPAC(NFLPFLPSUR,NTCPEC2)


      REAL,ALLOCATABLE:: SPRAB3C(:,:) 
      REAL,ALLOCATABLE:: SPRAB4C(:,:) 
      REAL,ALLOCATABLE:: SPRAB6C(:,:) 
      REAL,ALLOCATABLE:: SPRAB3N(:,:) 
      REAL,ALLOCATABLE:: SPRAB4N(:,:) 
      REAL,ALLOCATABLE:: SPRAB6N(:,:) 
      REAL,ALLOCATABLE:: SPRAT1C(:,:) 
      REAL,ALLOCATABLE:: SPRAT2C(:,:) 
      REAL,ALLOCATABLE:: SPRAT3C(:,:) 
      REAL,ALLOCATABLE:: SPRAT4C(:,:) 
      REAL,ALLOCATABLE:: SPRAT5C(:,:) 
      REAL,ALLOCATABLE:: SPRAT1N(:,:) 
      REAL,ALLOCATABLE:: SPRAT2N(:,:) 
      REAL,ALLOCATABLE:: SPRAT3N(:,:) 
      REAL,ALLOCATABLE:: SPRAT4N(:,:) 
      REAL,ALLOCATABLE:: SPRAT5N(:,:) 
      REAL,ALLOCATABLE:: SPCOR(:,:) 
      REAL,ALLOCATABLE:: SPAC(:,:) 

! -   


!     ------------------------------------------------------------------
      END MODULE YOMSPTC
