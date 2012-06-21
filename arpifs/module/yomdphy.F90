MODULE YOMDPHY


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!     DIMENSION DES TABLEAUX POINT DE GRILLE PHYSIQUE

!     NGP  : total number of fields in the physics array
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
!     NCSI : number of sea-ice levels
!     NCSNEC: number of snow levels in EC physics (specific for ECMWF) 
!     NTILES: number of surface tiles

!     NVPD : number of variables in the generic GPD.
!     NVSF : number of variables in the generic VARSF.
!     NVCLIP : number of variables in the generic VCLIP
!     NVCLIV : number of variables in the generic VCLIV
!     NVCLIN : number of variables in the generic VCLIN
!     NVCLIH : number of variables in the generic VCLIH
!     NVCLIA : number of variables in the generic VCLIA
!     NVCLIG : number of variables in the generic VCLIG
!     NVRADF : number of variables in the generic VRADF
!     NVEXTR : number of variables in the generic VEXTRA
!     NVXTR2 : number of variables in the generic VEXTR2
!     NVDIAG : number of variables in the generic VDIAG
!     NVCLIX : number of variables in the generic VCLIX
!     NVCLIU : number of variables in the generic VCLIU
!     NVO3ABC: number of variables in the generic VO3ABC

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
!     NPH9 : 1 ==> physic's fields at time t-dt allocated  0 ==> not
!     NPHS : 1 ==> physic's climatalogical flds allocated  0 ==> not

!     NVTEND: number of tendencies used in 2.order scheme
INTEGER_M :: NGP
INTEGER_M :: NGPP
INTEGER_M :: NVPD
INTEGER_M :: NVOC
INTEGER_M :: NVSO
INTEGER_M :: NVEG
INTEGER_M :: NVSC
INTEGER_M :: NVSG
INTEGER_M :: NVRS
INTEGER_M :: NVWV
INTEGER_M :: NVXP
INTEGER_M :: NVXP2
INTEGER_M :: NVCAN
INTEGER_M :: NCOC
INTEGER_M :: NCSS
INTEGER_M :: NCSV
INTEGER_M :: NCSN
INTEGER_M :: NCWV
INTEGER_M :: NCXP
INTEGER_M :: NCSI
INTEGER_M :: NCSNEC
INTEGER_M :: NTILES
INTEGER_M :: NTSL
INTEGER_M :: NVSF
INTEGER_M :: NVCLIP
INTEGER_M :: NVCLIV
INTEGER_M :: NVCLIN
INTEGER_M :: NVCLIH
INTEGER_M :: NVCLIA
INTEGER_M :: NVCLIG
INTEGER_M :: NVCLIU
INTEGER_M :: NVO3ABC
INTEGER_M :: NVRADF
INTEGER_M :: NVEXTR
INTEGER_M :: NVXTR2
INTEGER_M :: NVDIAG
INTEGER_M :: NCRADF
INTEGER_M :: NCEXTR
INTEGER_M :: NVCLIX
INTEGER_M :: NVCLIS
INTEGER_M :: NTOZ1D
INTEGER_M :: NTOZ2D
INTEGER_M :: NTOZ3D
INTEGER_M :: NTSSG
INTEGER_M :: NTVG
INTEGER_M :: NLOA
INTEGER_M :: NLOE
INTEGER_M :: NCHAC
INTEGER_M :: NCHIN
INTEGER_M :: NSIRA
INTEGER_M :: NPH0
INTEGER_M :: NPH9
INTEGER_M :: NPHS
INTEGER_M :: NVTEND
!     ------------------------------------------------------------------
END MODULE YOMDPHY
