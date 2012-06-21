MODULE TYPE_FPRQPHYS

! Purpose :
! -------
!    To define the internal type "TYPE_FPRQPHY" for the control of 
!    post-processed physical fields :
!      - %ICOD : Internal code number of the field
!      - %IVEC : Information about tensor aspect of the field in spectral space :
!        -j : vector 2nd momentum corresponding to the field nr j
!         0 : "scalar" 
!         1 : vector 1st momentum
!      - %ILEV : the number of vertical levels
!      - %ILVP : the vertical levels pointers
!      - %IDOM : the number of subdomains for each level
!      - %IDMP : the subdomains pointers for each level
!      - %CLBF : originating buffer ("PHY", "CFU", "XFU")
!      - %IMPR : field pointer in originating buffer
!      - %LLXR : .TRUE. if the field is an auxilary one (not to be written out to file)
!        
! Interface :
! ---------
!    Empty.

! External :
! --------
!    None.

! Method :
! ------
!    See Documentation.

! Reference :
! ---------
!    Fullpos technical & users guide.

! Author :
! ------
!    Ryad El Khatib *METEO-FRANCE*

! Modifications :
! -------------
! Original : 2003-03-03
!-----------------------------------------------------------------------------

#include "tsmbkind.h"

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC TYPE_FPRQPHY      ,ALLOCATE_FPRQPHY, DEALLOCATE_FPRQPHY, &
     & ALLOCATED_FPRQPHY ,INQUIRE_FPRQPHY

TYPE TYPE_FPRQPHY
  LOGICAL,   POINTER :: LLXR(:)
  INTEGER_M, POINTER :: ICOD(:)
  INTEGER_M, POINTER :: IVEC(:)
  INTEGER_M, POINTER :: ILEV(:)
  INTEGER_M, POINTER :: ILVP(:,:)
  INTEGER_M, POINTER :: IDOM(:,:)
  INTEGER_M, POINTER :: IDMP(:,:,:)
  INTEGER_M, POINTER :: IMPR(:)
  CHARACTER(LEN=8), POINTER :: CLBF(:)
END TYPE TYPE_FPRQPHY

!-----------------------------------------------------------------------------

CONTAINS

  SUBROUTINE ALLOCATE_FPRQPHY(PTYPE,KDOM,KLEV,KDIM)

  TYPE(TYPE_FPRQPHY) :: PTYPE
  INTEGER_M,          INTENT(IN) :: KLEV, KDOM, KDIM 

! KDOM : number of subdomains
! KLEV : number of levels
! KDIM : number of fields

  IF (ALLOCATED_FPRQPHY(PTYPE)) CALL DEALLOCATE_FPRQPHY(PTYPE)

  ALLOCATE(PTYPE%LLXR(KDIM))
  ALLOCATE(PTYPE%ICOD(KDIM))
  ALLOCATE(PTYPE%IVEC(KDIM))
  ALLOCATE(PTYPE%ILEV(KDIM))
  ALLOCATE(PTYPE%ILVP(KLEV,KDIM))
  ALLOCATE(PTYPE%IDOM(KLEV,KDIM))
  ALLOCATE(PTYPE%IDMP(KDOM,KLEV,KDIM))
  ALLOCATE(PTYPE%CLBF(KDIM))
  ALLOCATE(PTYPE%IMPR(KDIM))

  END SUBROUTINE ALLOCATE_FPRQPHY

  SUBROUTINE DEALLOCATE_FPRQPHY(PTYPE)

  TYPE(TYPE_FPRQPHY) :: PTYPE

  DEALLOCATE(PTYPE%LLXR)
  DEALLOCATE(PTYPE%ICOD)
  DEALLOCATE(PTYPE%IVEC)
  DEALLOCATE(PTYPE%ILEV)
  DEALLOCATE(PTYPE%ILVP)
  DEALLOCATE(PTYPE%IDOM)
  DEALLOCATE(PTYPE%IDMP)
  DEALLOCATE(PTYPE%CLBF)
  DEALLOCATE(PTYPE%IMPR)

  END SUBROUTINE DEALLOCATE_FPRQPHY

  LOGICAL FUNCTION ALLOCATED_FPRQPHY(PTYPE)

    TYPE(TYPE_FPRQPHY), INTENT(IN) :: PTYPE 

    ALLOCATED_FPRQPHY = &
     & ASSOCIATED(PTYPE%LLXR).AND. &
     & ASSOCIATED(PTYPE%ICOD).AND. &
     & ASSOCIATED(PTYPE%IVEC).AND. &
     & ASSOCIATED(PTYPE%ILEV).AND. &
     & ASSOCIATED(PTYPE%ILVP).AND. &
     & ASSOCIATED(PTYPE%IDOM).AND. &
     & ASSOCIATED(PTYPE%IDMP).AND. &
     & ASSOCIATED(PTYPE%CLBF).AND. &
     & ASSOCIATED(PTYPE%IMPR)

  END FUNCTION ALLOCATED_FPRQPHY

  SUBROUTINE INQUIRE_FPRQPHY(PTYPE,CDNAME,KULOUT)

! PTYPE  : structure variable
! CDNAME : structure name
! KULOUT : output logical unit number

  TYPE(TYPE_FPRQPHY), INTENT(IN) :: PTYPE
  CHARACTER(LEN=*),   INTENT(IN) :: CDNAME
  INTEGER_M,          INTENT(IN) :: KULOUT

! CLFMT  : format for output

  CHARACTER(LEN=36) :: CLFMT
  CLFMT='(1X,''ARRAY '',A,A7,'' ALLOCATED '',8I8)'

  WRITE(KULOUT,CLFMT) CDNAME,'%LLXR  ',SIZE(PTYPE%LLXR),SHAPE(PTYPE%LLXR)
  WRITE(KULOUT,CLFMT) CDNAME,'%ICOD  ',SIZE(PTYPE%ICOD),SHAPE(PTYPE%ICOD)
  WRITE(KULOUT,CLFMT) CDNAME,'%IVEC  ',SIZE(PTYPE%IVEC),SHAPE(PTYPE%IVEC)
  WRITE(KULOUT,CLFMT) CDNAME,'%ILEV  ',SIZE(PTYPE%ILEV),SHAPE(PTYPE%ILEV)
  WRITE(KULOUT,CLFMT) CDNAME,'%ILVP  ',SIZE(PTYPE%ILVP),SHAPE(PTYPE%ILVP)
  WRITE(KULOUT,CLFMT) CDNAME,'%IDOM  ',SIZE(PTYPE%IDOM),SHAPE(PTYPE%IDOM)
  WRITE(KULOUT,CLFMT) CDNAME,'%IDMP  ',SIZE(PTYPE%IDMP),SHAPE(PTYPE%IDMP)
  WRITE(KULOUT,CLFMT) CDNAME,'%CLBF  ',SIZE(PTYPE%CLBF),SHAPE(PTYPE%CLBF)
  WRITE(KULOUT,CLFMT) CDNAME,'%IMPR  ',SIZE(PTYPE%IMPR),SHAPE(PTYPE%IMPR)

  END SUBROUTINE INQUIRE_FPRQPHY

END MODULE TYPE_FPRQPHYS
