      MODULE YOMDPHY

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!     DIMENSION DES TABLEAUX POINT DE GRILLE PHYSIQUE

!     NGP  : total number of fields in the physics array
!     NGP5 : total number of fields in the physics array (trajectory)
!     NGPP : number of fields in the prognostic physics array
!     NVOC : number of variables in the generic OCEAN.
!     NVSO : number of variables in the generic SOILB.
!     NVEG : number of variables in the generic VEGET.
!     NVSC : number of variables in the generic SNOWC.
!     NVSG : number of variables in the generic SNOWG.
!     NVRS : number of variables in the generic RESVR.
!     NVWV : number of variables in the generic WAVES.
!     NVXP : number of variables in the generic EXTRP.
!     NVXP2: number of variables in the generic XTRP2.
!     NVCAN: number of variables in the generic CANRI (specific for CANARI OI).

!     NCOC : number of levels in OCEAN
!     NCSS : number of levels in SOILB
!     NCSV : number of levels in VEGET
!     NCSN : number of levels in SNOWC
!     NCWV : number of levels in WAVES
!     NCXP : number of levels in EXTRP

!     NVPD : number of variables in the generic GPD.
!     NVSF : number of variables in the generic VARSF.
!     NVCLIP : number of variables in the generic VCLIP
!     NVCLIV : number of variables in the generic VCLIV
!     NVCLIN : number of variables in the generic VCLIN
!     NVCLIA : number of variables in the generic VCLIA
!     NVCLIG : number of variables in the generic VCLIG
!     NVRADF : number of variables in the generic VRADF
!     NVEXTR : number of variables in the generic VEXTRA
!     NVXTR2 : number of variables in the generic VEXTR2
!     NVDIAG : number of variables in the generic VDIAG
!     NVCLIX : number of variables in the generic VCLIX
!     NVCLIU : number of variables in the generic VCLIU

!     NCRADF : number of levels in the generic VRADF
!     NCEXTR : number of levels in the generic VEXTRA

!     NTSL : nombre de types de sols nus.
!     NTSV : nombre de types de vegetations.
!     NTOZ1D: 1 si representation 1D des NVCLIS variables , 0 sinon
!     NTOZ2D: 1 si representation 2D des NVCLIS variables , 0 sinon
!     NTOZ3D: 1 si representation 3D des NVCLIS variables , 0 sinon
!     NLOA : nombre de longueurs d'ondes pour le spectre d'albedo.
!     NLOE : nombre de longueurs d'ondes pour le spectre d'emissivite.
!     NTSSG : number of surface temperatures for subgrid diagnostics

!     NCHAC: nombre de champs a accumuler.
!     NCHIN: nombre de champs instantanes.
!     NSIRA: nombre d'intervales spectraux pour les diagnostiques de
!            flux radiatif a p=0 et p=ps.

!     NPH0 : 1 ==> physic's fields at time t    allocated, 0 ==> not
!     NPH5 : 1 ==> physic's fields at time traj allocated  0 ==> not
!     NPH9 : 1 ==> physic's fields at time t-dt allocated  0 ==> not
!     NPHS : 1 ==> physic's climatalogical flds allocated  0 ==> not


      INTEGER NGP 
      INTEGER NGPP 
      INTEGER NVPD 
      INTEGER NGP5 
      INTEGER NVOC 
      INTEGER NVSO 
      INTEGER NVEG 
      INTEGER NVSC 
      INTEGER NVSG 
      INTEGER NVRS 
      INTEGER NVWV 
      INTEGER NVXP 
      INTEGER NVXP2 
      INTEGER NVCAN
      INTEGER NCOC 
      INTEGER NCSS 
      INTEGER NCSV 
      INTEGER NCSN 
      INTEGER NCWV 
      INTEGER NCXP 
      INTEGER NTSL 
      INTEGER NVSF 
      INTEGER NVCLIP 
      INTEGER NVCLIV 
      INTEGER NVCLIN 
      INTEGER NVCLIA 
      INTEGER NVCLIG 
      INTEGER NVCLIU 
      INTEGER NVRADF 
      INTEGER NVEXTR 
      INTEGER NVXTR2 
      INTEGER NVDIAG 
      INTEGER NCRADF 
      INTEGER NCEXTR 
      INTEGER NVCLIX 
      INTEGER NVCLIS 
      INTEGER NTOZ1D
      INTEGER NTOZ2D 
      INTEGER NTOZ3D 
      INTEGER NTSSG 
      INTEGER NTVG 
      INTEGER NLOA 
      INTEGER NLOE 
      INTEGER NCHAC 
      INTEGER NCHIN 
      INTEGER NSIRA 
      INTEGER NPH0 
      INTEGER NPH5 
      INTEGER NPH9 
      INTEGER NPHS 
!     ------------------------------------------------------------------
      END MODULE YOMDPHY
