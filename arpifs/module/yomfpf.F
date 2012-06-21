      MODULE YOMFPF

      USE PARFPOS

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Full-POS spectral filter

! NFMAX  : maximum truncation of the output subdomains

! LFPFIL : .TRUE. if "THX" filter for derived fields is active
! RFPEPS : maximum relative distance between the asymptot and the filtering
!          function outside the window
! NFPWID : width of the window where the filtering function is strongly
!          decreasing ; defined as a deviation
! RFPFIL : value of the filter for each zonal wavenumber and each subdomain
! RFPMAT : filtering matrixes

! LFPBEL : .TRUE. if "bell-shape" filter is active for other fields than
!           geopotential, temperature or medium sea level pressure
! RFPBEL : coefficient of the exponential function in the "bell-shape" filter
!          for other fields than geopotential, temperature or msl pressure

! LFPBEG : .TRUE. if "bell-shape" filter is active for geopotential
! RFPBEG : coefficient of the exponential function in the "bell-shape" filter
!          for geopotential

! LFPBET : .TRUE. if "bell-shape" filter is active for temperature
! RFPBET : coefficient of the exponential function in the "bell-shape" filter
!          for temperature

! LFPBEP : .TRUE. if "bell-shape" filter is active for msl pressure
! RFPBEP : coefficient of the exponential function in the "bell-shape" filter
!          for msl pressure

! LFPBEH : .TRUE. if "bell-shape" filter is active for relative moisture
! RFPBEH : coefficient of the exponential function in the "bell-shape" filter
!          for relative moisture

! LFPBED :  .TRUE. if "bell-shape" filter is active for "derivatives"
! RFPBED : coefficient of the exponential function in the "bell-shape" filter
!          for "derivatives"

! LFPBE  : .TRUE. if any of LFPBEx

!      REAL RFPFIL(0:NCMAX,NFPDOM)
!      REAL RFPMAT((NSMAX+1)*(NSMAX+2)*(2*NSMAX+3)/6,NFPDOM)

      INTEGER NFMAX(JPOSDOM) 
      REAL,ALLOCATABLE:: RFPFIL(:,:) 
      REAL,ALLOCATABLE:: RFPMAT(:,:) 

      INTEGER NFPWID 
      REAL RFPEPS 
      REAL RFPBEL 
      REAL RFPBEG 
      REAL RFPBET 
      REAL RFPBEP 
      REAL RFPBEH 
      REAL RFPBED 
      LOGICAL LFPFIL 
      LOGICAL LFPBEL 
      LOGICAL LFPBEG 
      LOGICAL LFPBET 
      LOGICAL LFPBEP 
      LOGICAL LFPBEH 
      LOGICAL LFPBED 
      LOGICAL LFPBE 

! -   


!     ------------------------------------------------------------------
      END MODULE YOMFPF
