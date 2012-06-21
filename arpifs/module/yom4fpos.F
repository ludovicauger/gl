      MODULE YOM4FPOS

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Full-POS working arrays - level 4

! === DYNAMIC POST-PROCESSING ===

!     DIMENSIONING :

!     NTFPP  : total number of fields in P levels
!     NTFPH  : total number of fields in H levels
!     NTFPTH : total number of fields in THETA levels
!     NTFPPV : total number of fields in PV levels
!     NTFPS  : total number of fields in eta levels

!     NOFPP  : total number of P levels for each field
!     NOFPH  : total number of H levels for each field
!     NOFPTH : total number of THETA levels for each field
!     NOFPPV : total number of PV levels for each field
!     NOFPS  : total number of eta levels for each field

!     NAFPP  : total number of subdomains for each P level of each field
!     NAFPH  : total number of subdomains for each H level of each field
!     NAFPT  : total number of subdomains for each THETA level of each field
!     NAFPV  : total number of subdomains for each PV level of each field
!     NAFPS  : total number of subdomains for each eta level of each field

!     NOFP2F : total number of 2D fields
!     NOFP2A : total number of subdomains for each 2D field

!     INDEX ARRAYS :

!     NCPFP : field pointers in P levels
!     NCHFP : field pointers in H levels
!     NCTFP : field pointers in THETA levels
!     NCVFP : field pointers in PV levels
!     NCSFP : field pointers in eta levels

!     NPFP : P     level pointers for each field
!     NHFP : H     level pointers for each field
!     NTFP : THETA level pointers for each field
!     NVFP : PV    level pointers for each field
!     NSFP : eta   level pointers for each field

!     NIPFP : subdomain index for each P level of each field
!     NIHFP : subdomain index for each H level of each field
!     NITFP : subdomain index for each THETA level of each field
!     NIVFP : subdomain index for each PV level of each field
!     NISFP : subdomain index for each eta level of each field

!     NC2FP : 2-D field pointers
!     NI2FP : subdomain index for each 2D field

! === LAGGED PHYSIC/FLUXES POST-PROCESSING ===

!     DIMENSIONING :

!     NPHYFPB9 : number of physical fields
!     NXFUFPB9 : number of instantaneous fluxes

!     NAPHYFP9 : number of subdomains for each physical field
!     NAXFUFP9 : number of subdomains for each instantaneous flux

!     INDEX ARRAYS :

!     NCPHYFP9: field pointers of physics
!     NCXFUFP9: field pointers of inst. fluxes

!     NIPHYFP9 : subdomain index for each physical field
!     NIXFUFP9 : subdomain index for each instantaneous flux

!     INTEGER NOFPP(NFP3DF)
!     INTEGER NOFPH(NFP3DF)
!     INTEGER NOFPTH(NFP3DF)
!     INTEGER NOFPPV(NFP3DF)
!     INTEGER NOFPS(NFP3DF)
!     INTEGER NAFPP(NFP3P,NFP3DF)
!     INTEGER NAFPH(NFP3H,NFP3DF)
!     INTEGER NAFPT(NFP3TH,NFP3DF)
!     INTEGER NAFPV(NFP3PV,NFP3DF)
!     INTEGER NAFPS(NFP3S,NFP3DF)
!     INTEGER NCPFP(NFP3DF)
!     INTEGER NCHFP(NFP3DF)
!     INTEGER NCTFP(NFP3DF)
!     INTEGER NCVFP(NFP3DF)
!     INTEGER NCSFP(NFP3DF)
!     INTEGER NIPFP(NFPDOM,NFP3P,NFP3DF)
!     INTEGER NIHFP(NFPDOM,NFP3H,NFP3DF)
!     INTEGER NITFP(NFPDOM,NFP3TH,NFP3DF)
!     INTEGER NIVFP(NFPDOM,NFP3PV,NFP3DF)
!     INTEGER NISFP(NFPDOM,NFP3S,NFP3DF)
!     INTEGER NPFP(NFP3P,NFP3DF)
!     INTEGER NHFP(NFP3H,NFP3DF)
!     INTEGER NTFP(NFP3TH,NFP3DF)
!     INTEGER NVFP(NFP3PV,NFP3DF)
!     INTEGER NSFP(NFP3S,NFP3DF)

!     INTEGER NOFP2A(NFP2DF)
!     INTEGER NC2FP(NFP2DF)
!     INTEGER NI2FP(NFPDOM,NFP2DF)

!     INTEGER NAPHYFP9(NFPPHY)
!     INTEGER NAXFUFP9(NFPXFU)
!     INTEGER NCPHYFP9(NFPPHY)
!     INTEGER NCXFUFP9(NFPXFU)
!     INTEGER NIPHYFP9(NFPDOM,NFPPHY)
!     INTEGER NIXFUFP9(NFPDOM,NFPXFU)



      INTEGER,ALLOCATABLE:: NOFPP(:) 
      INTEGER,ALLOCATABLE:: NOFPH(:) 
      INTEGER,ALLOCATABLE:: NOFPS(:) 
      INTEGER,ALLOCATABLE:: NOFPPV(:) 
      INTEGER,ALLOCATABLE:: NOFPTH(:) 
      INTEGER,ALLOCATABLE:: NCPFP(:) 
      INTEGER,ALLOCATABLE:: NCHFP(:) 
      INTEGER,ALLOCATABLE:: NCTFP(:) 
      INTEGER,ALLOCATABLE:: NCVFP(:) 
      INTEGER,ALLOCATABLE:: NCSFP(:) 
      INTEGER,ALLOCATABLE:: NAFPP(:,:) 
      INTEGER,ALLOCATABLE:: NAFPH(:,:) 
      INTEGER,ALLOCATABLE:: NAFPT(:,:) 
      INTEGER,ALLOCATABLE:: NAFPV(:,:) 
      INTEGER,ALLOCATABLE:: NAFPS(:,:) 
      INTEGER,ALLOCATABLE:: NIPFP(:,:,:) 
      INTEGER,ALLOCATABLE:: NIHFP(:,:,:) 
      INTEGER,ALLOCATABLE:: NITFP(:,:,:) 
      INTEGER,ALLOCATABLE:: NIVFP(:,:,:) 
      INTEGER,ALLOCATABLE:: NISFP(:,:,:) 
      INTEGER,ALLOCATABLE:: NPFP(:,:) 
      INTEGER,ALLOCATABLE:: NHFP(:,:) 
      INTEGER,ALLOCATABLE:: NTFP(:,:) 
      INTEGER,ALLOCATABLE:: NVFP(:,:) 
      INTEGER,ALLOCATABLE:: NSFP(:,:) 

      INTEGER,ALLOCATABLE:: NOFP2A(:) 
      INTEGER,ALLOCATABLE:: NC2FP(:) 
      INTEGER,ALLOCATABLE:: NI2FP(:,:) 

      INTEGER,ALLOCATABLE:: NAPHYFP9(:) 
      INTEGER,ALLOCATABLE:: NAXFUFP9(:) 
      INTEGER,ALLOCATABLE:: NCPHYFP9(:) 
      INTEGER,ALLOCATABLE:: NCXFUFP9(:) 
      INTEGER,ALLOCATABLE:: NIPHYFP9(:,:) 
      INTEGER,ALLOCATABLE:: NIXFUFP9(:,:) 


      INTEGER NPHYFPB9 
      INTEGER NXFUFPB9 
      INTEGER NOFP2F 
      INTEGER NTFPP 
      INTEGER NTFPH 
      INTEGER NTFPTH 
      INTEGER NTFPPV 
      INTEGER NTFPS 



!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOM4FPOS
