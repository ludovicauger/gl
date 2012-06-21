MODULE YOM4FPOS


#include "tsmbkind.h"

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

!     INTEGER NOFPP(NFP3DFP)
!     INTEGER NOFPH(NFP3DFH)
!     INTEGER NOFPTH(NFP3DFT)
!     INTEGER NOFPPV(NFP3DFV)
!     INTEGER NOFPS(NFP3DFS)
!     INTEGER NAFPP(NFP3P,NFP3DFP)
!     INTEGER NAFPH(NFP3H,NFP3DFH)
!     INTEGER NAFPT(NFP3TH,NFP3DFT)
!     INTEGER NAFPV(NFP3PV,NFP3DFV)
!     INTEGER NAFPS(NFP3S,NFP3DFS)
!     INTEGER NCPFP(NFP3DFP)
!     INTEGER NCHFP(NFP3DFH)
!     INTEGER NCTFP(NFP3DFT)
!     INTEGER NCVFP(NFP3DFV)
!     INTEGER NCSFP(NFP3DFS)
!     INTEGER NIPFP(NFPDOM,NFP3P,NFP3DFP)
!     INTEGER NIHFP(NFPDOM,NFP3H,NFP3DFH)
!     INTEGER NITFP(NFPDOM,NFP3TH,NFP3DFT)
!     INTEGER NIVFP(NFPDOM,NFP3PV,NFP3DFV)
!     INTEGER NISFP(NFPDOM,NFP3S,NFP3DFS)
!     INTEGER NPFP(NFP3P,NFP3DFP)
!     INTEGER NHFP(NFP3H,NFP3DFH)
!     INTEGER NTFP(NFP3TH,NFP3DFT)
!     INTEGER NVFP(NFP3PV,NFP3DFV)
!     INTEGER NSFP(NFP3S,NFP3DFS)

!     INTEGER NOFP2A(NFP2DF)
!     INTEGER NC2FP(NFP2DF)
!     INTEGER NI2FP(NFPDOM,NFP2DF)

!     INTEGER NAPHYFP9(NFPPHY)
!     INTEGER NAXFUFP9(NFPXFU)
!     INTEGER NCPHYFP9(NFPPHY)
!     INTEGER NCXFUFP9(NFPXFU)
!     INTEGER NIPHYFP9(NFPDOM,NFPPHY)
!     INTEGER NIXFUFP9(NFPDOM,NFPXFU)



INTEGER_M,ALLOCATABLE:: NOFPP(:)
INTEGER_M,ALLOCATABLE:: NOFPH(:)
INTEGER_M,ALLOCATABLE:: NOFPS(:)
INTEGER_M,ALLOCATABLE:: NOFPPV(:)
INTEGER_M,ALLOCATABLE:: NOFPTH(:)
INTEGER_M,ALLOCATABLE:: NCPFP(:)
INTEGER_M,ALLOCATABLE:: NCHFP(:)
INTEGER_M,ALLOCATABLE:: NCTFP(:)
INTEGER_M,ALLOCATABLE:: NCVFP(:)
INTEGER_M,ALLOCATABLE:: NCSFP(:)
INTEGER_M,ALLOCATABLE:: NAFPP(:,:)
INTEGER_M,ALLOCATABLE:: NAFPH(:,:)
INTEGER_M,ALLOCATABLE:: NAFPT(:,:)
INTEGER_M,ALLOCATABLE:: NAFPV(:,:)
INTEGER_M,ALLOCATABLE:: NAFPS(:,:)
INTEGER_M,ALLOCATABLE:: NIPFP(:,:,:)
INTEGER_M,ALLOCATABLE:: NIHFP(:,:,:)
INTEGER_M,ALLOCATABLE:: NITFP(:,:,:)
INTEGER_M,ALLOCATABLE:: NIVFP(:,:,:)
INTEGER_M,ALLOCATABLE:: NISFP(:,:,:)
INTEGER_M,ALLOCATABLE:: NPFP(:,:)
INTEGER_M,ALLOCATABLE:: NHFP(:,:)
INTEGER_M,ALLOCATABLE:: NTFP(:,:)
INTEGER_M,ALLOCATABLE:: NVFP(:,:)
INTEGER_M,ALLOCATABLE:: NSFP(:,:)

INTEGER_M,ALLOCATABLE:: NOFP2A(:)
INTEGER_M,ALLOCATABLE:: NC2FP(:)
INTEGER_M,ALLOCATABLE:: NI2FP(:,:)

INTEGER_M,ALLOCATABLE:: NAPHYFP9(:)
INTEGER_M,ALLOCATABLE:: NAXFUFP9(:)
INTEGER_M,ALLOCATABLE:: NCPHYFP9(:)
INTEGER_M,ALLOCATABLE:: NCXFUFP9(:)
INTEGER_M,ALLOCATABLE:: NIPHYFP9(:,:)
INTEGER_M,ALLOCATABLE:: NIXFUFP9(:,:)


INTEGER_M :: NPHYFPB9
INTEGER_M :: NXFUFPB9
INTEGER_M :: NOFP2F
INTEGER_M :: NTFPP
INTEGER_M :: NTFPH
INTEGER_M :: NTFPTH
INTEGER_M :: NTFPPV
INTEGER_M :: NTFPS



!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOM4FPOS
