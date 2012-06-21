MODULE FULLPOS_TYPES

!     Purpose.
!     --------
!        FULLPOS_TYPES defines the types used for the post-processing control :
!        "fullpos_descriptor", giving : 
!         - %CLNAME : the ARPEGE field name,
!         - %IGRIB  : the GRIB code,
!         - %IBITS  : the number of bits for packing before writing out to file,
!         - %INTER  : the kind of horizontal interpolation (quadratic, bilinear, nearest point)
!         - %IORDR  : the horizontal derivative order of the field 
!           (0=scalar, 1=vector/U momentum, 2=horizontal derivative on vector quantity)
!           (9=scalar quantity computed from horizontal derivatives)
!           (<0 : vector/V momentum, where %IORDR=-%ICOD(U-associated momentum)
!         - %LLGP   : the horizontal representation : gridpoint (T) or spectral (F)
!         - %ICOD an INTERNAL code number to localize a specific field among all fields
!         - %CLNIL  : the INTERNAL list of STEPO(5:5) configurations not working for this field
!         - %ILMOD  : an INTERNAL code number telling whether or not the field is primitive 
!           or not for the post-processing, and if so : whether it is a surface field or not.
!
!         "fullpos_request", giving :
!         - %LL    : whether or not the computation is requested
!         - %LLSRF : whether the field is a 2D field (.T.) or a 3D field (.F.)
!         - %IFIT  : whether or not the field is to be fitted (1) or not (0)
!         - %IDIL  : whether the field should be dilated on the the max. resolution
!           spectral space (1) or not (0)
!         - %ISKP  : the number of fields to be reserved for the computation in gridpoint space
!         - %ILED  : Information about tensor aspect of the field :
!            0 : "scalar" 
!            1 : vector 1st momentum
!           -j : vector 2nd momentum corresponding to the field nr j
!            2 : Vorticity as (U,V)
!            3 : Divergence as (U,V)
!         - %ILEI  : the special computation to be applied after the spectral direct transforms :
!            j >= 0 : (scalar) Nothing to do
!            j <= 0 : vector
!            -1 : Vor to be transformed into (U,V)
!            -2 : Div to be transformed into (U,V)
!         - %ILEV  : the number of vertical levels
!         - %ILVP  : the vertical levels pointers
!         - %IDOM  : the number of subdomains for each level
!         - %IDMP  : the subdomains pointers for each level
!         - %IGPX  : the data array pointers for gridpoint fields (GAUX)
!         - %IGT1(:)  : the data array pointers for spectrally fitted fields : 
!            (0) : pointer after spectral fit (GT0)
!            (1) : main field pointer before spectral fit (GT1)
!            (2) : secondary field pointer (if any) before spectral fit (GT1)
!         - %IGFP  : the data array pointers for horizontally interpolated fields (DYNFP)
!         - %ISET : the processor (V-)set number for each level of each field
!         - %ILOC : the location of the field in the local V-set spectral array
!         - %ISPD : the number of arrays the field is spread over (for stretching only)
!        
!           
!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE* thanks to Mike Fisher *ECMWF*

!     Modifications.
!     --------------
!        Original : 2000-08-18
!    R. El Khatib : 01-03-28 Redefinition of QFPTYPE%ILED, QFPTYPE%ILEI
!     ------------------------------------------------------------------

#include "tsmbkind.h"

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC fullpos_descriptor,&
     & TFP_SETUP,&
     & CTRL_TFP,&
     & fullpos_request,&
     & ALLOCATE_FULLPOS_REQUEST,&
     & DEALLOCATE_FULLPOS_REQUEST,&
     & ALLOCATED_FULLPOS_REQUEST

TYPE fullpos_descriptor 
  CHARACTER(LEN=16) :: CLNAME
  INTEGER_M :: IGRIB
  INTEGER_M :: IBITS
  INTEGER_M :: INTER
  INTEGER_M :: IORDR
  LOGICAL   :: LLGP
  INTEGER_M :: ICOD
  CHARACTER(LEN=10) :: CLNIL
  INTEGER_M :: ILMOD
END TYPE fullpos_descriptor

TYPE fullpos_request
  LOGICAL,   POINTER :: LL(:)
  LOGICAL,   POINTER :: LLSRF(:)
  INTEGER_M, POINTER :: IFIT(:)
  INTEGER_M, POINTER :: IDIL(:)
  INTEGER_M, POINTER :: ISKP(:)
  INTEGER_M, POINTER :: ILED(:)
  INTEGER_M, POINTER :: ILEI(:)
  INTEGER_M, POINTER :: ILEV(:)
  INTEGER_M, POINTER :: ILVP(:,:)
  INTEGER_M, POINTER :: IDOM(:,:)
  INTEGER_M, POINTER :: IDMP(:,:,:)
  INTEGER_M, POINTER :: IGPX(:)
  INTEGER_M, POINTER :: IGT1(:,:)
  INTEGER_M, POINTER :: IGFP(:)
  INTEGER_M, POINTER :: ISET(:,:)
  INTEGER_M, POINTER :: ILOC(:,:)
  INTEGER_M, POINTER :: ISPD(:,:)
END TYPE fullpos_request

!-----------------------------------------------------------------------

CONTAINS

  TYPE(fullpos_descriptor) FUNCTION TFP_SETUP(CDNAME,KGRIB,KBITS,KNTER,LDGP)

    CHARACTER(LEN=*) :: CDNAME
    INTEGER_M :: KGRIB
    INTEGER_M :: KBITS
    INTEGER_M :: KNTER
    LOGICAL :: LDGP

    INTEGER_M :: ILEN

    ILEN=MIN(16,LEN(CDNAME)) 

    TFP_SETUP%CLNAME=CDNAME(1:ILEN)
    TFP_SETUP%IGRIB=KGRIB
    TFP_SETUP%IBITS=KBITS
    TFP_SETUP%INTER=KNTER
    TFP_SETUP%IORDR=999
    TFP_SETUP%LLGP=LDGP
    TFP_SETUP%ICOD=999
    TFP_SETUP%CLNIL=' '
    TFP_SETUP%ILMOD=0

  END FUNCTION TFP_SETUP

  SUBROUTINE CTRL_TFP(PTYPE,KCOD,KORDR,CDNIL)

    TYPE(fullpos_descriptor) :: PTYPE
    INTEGER_M :: KCOD
    INTEGER_M :: KORDR
    CHARACTER(LEN=*) CDNIL

    PTYPE%IORDR=KORDR
    PTYPE%ICOD=KCOD
    PTYPE%CLNIL=CDNIL

  END SUBROUTINE CTRL_TFP

  SUBROUTINE ALLOCATE_FULLPOS_REQUEST(PTYPE,KDOM,KLEV,KDIM)

  TYPE(fullpos_request) :: PTYPE
  INTEGER_M, INTENT(IN) :: KLEV, KDOM, KDIM 

! KDOM : number of subdomains
! KLEV : number of levels
! KDIM : number of fields

  ALLOCATE(PTYPE%LL(KDIM))
  ALLOCATE(PTYPE%LLSRF(KDIM))
  ALLOCATE(PTYPE%IFIT(KDIM))
  ALLOCATE(PTYPE%IDIL(KDIM))
  ALLOCATE(PTYPE%ISKP(KDIM))
  ALLOCATE(PTYPE%ILED(KDIM))
  ALLOCATE(PTYPE%ILEI(KDIM))
  ALLOCATE(PTYPE%ILEV(KDIM))
  ALLOCATE(PTYPE%ILVP(KLEV,KDIM))
  ALLOCATE(PTYPE%IDOM(KLEV,KDIM))
  ALLOCATE(PTYPE%IDMP(KDOM,KLEV,KDIM))
  ALLOCATE(PTYPE%IGPX(KDIM))
  ALLOCATE(PTYPE%IGT1(KDIM,0:2))
  ALLOCATE(PTYPE%IGFP(KDIM))
  ALLOCATE(PTYPE%ISET(KLEV,KDIM))
  ALLOCATE(PTYPE%ILOC(KLEV,KDIM))
  ALLOCATE(PTYPE%ISPD(KLEV,KDIM))

  END SUBROUTINE ALLOCATE_FULLPOS_REQUEST

  SUBROUTINE DEALLOCATE_FULLPOS_REQUEST(PTYPE)

  TYPE(fullpos_request) :: PTYPE

  DEALLOCATE(PTYPE%LL)
  DEALLOCATE(PTYPE%LLSRF)
  DEALLOCATE(PTYPE%IFIT)
  DEALLOCATE(PTYPE%IDIL)
  DEALLOCATE(PTYPE%ISKP)
  DEALLOCATE(PTYPE%ILED)
  DEALLOCATE(PTYPE%ILEI)
  DEALLOCATE(PTYPE%ILEV)
  DEALLOCATE(PTYPE%ILVP)
  DEALLOCATE(PTYPE%IDOM)
  DEALLOCATE(PTYPE%IDMP)
  DEALLOCATE(PTYPE%IGPX)
  DEALLOCATE(PTYPE%IGT1)
  DEALLOCATE(PTYPE%IGFP)
  DEALLOCATE(PTYPE%ISET)
  DEALLOCATE(PTYPE%ILOC)
  DEALLOCATE(PTYPE%ISPD)

  END SUBROUTINE DEALLOCATE_FULLPOS_REQUEST

  LOGICAL FUNCTION ALLOCATED_FULLPOS_REQUEST(PTYPE)

    TYPE(fullpos_request) :: PTYPE 
    ALLOCATED_FULLPOS_REQUEST = &
     &ASSOCIATED(PTYPE%LL  ).AND.&
     &ASSOCIATED(PTYPE%LLSRF).AND.&
     &ASSOCIATED(PTYPE%IFIT).AND.&
     &ASSOCIATED(PTYPE%IDIL).AND.&
     &ASSOCIATED(PTYPE%ISKP).AND.&
     &ASSOCIATED(PTYPE%ILED).AND.&
     &ASSOCIATED(PTYPE%ILEI).AND.&
     &ASSOCIATED(PTYPE%ILEV).AND.&
     &ASSOCIATED(PTYPE%ILVP).AND.&
     &ASSOCIATED(PTYPE%IDOM).AND.&
     &ASSOCIATED(PTYPE%IDMP).AND.&
     &ASSOCIATED(PTYPE%IGPX).AND.&
     &ASSOCIATED(PTYPE%IGT1).AND.&
     &ASSOCIATED(PTYPE%IGFP).AND.&
     &ASSOCIATED(PTYPE%ISET).AND.&
     &ASSOCIATED(PTYPE%ILOC).AND.&
     &ASSOCIATED(PTYPE%ISPD)

  END FUNCTION ALLOCATED_FULLPOS_REQUEST
END MODULE FULLPOS_TYPES
