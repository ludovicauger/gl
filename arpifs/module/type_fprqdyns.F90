MODULE TYPE_FPRQDYNS

! Purpose :
! -------
!    To define the internal type "TYPE_FPRQDYN" for the control of 
!    post-processed dynamic fields for a given vertical post-processing level :
!      - %LL    : .TRUE. if the computation of the field is needed
!      - %ISF   : spectral computation :
!                 0 : no spectral fit
!                 1 : spectral fit only
!                 2 : spectral fit + gaussian filter in the model spectral space
!                 3 : spectral fit + gaussian filter in the spectral space of 
!                     homogenous resolution (stretched model only)
!        spectral space (1) or not (0)
!      - %ISKP  : the number of fields to be reserved for the computation in gridpoint space
!      - %ILED  : Information about tensor aspect of the field in spectral space :
!        -j : vector 2nd momentum corresponding to the field nr j
!         0 : "scalar" 
!         1 : vector 1st momentum
!         2 : Vorticity as (U,V)
!         3 : Divergence as (U,V)
!      - %ILEV  : the number of vertical levels
!      - %ILVP  : the vertical levels pointers
!      - %IDOM  : the number of subdomains for each level
!      - %IDMP  : the subdomains pointers for each level
!      - %IGPX  : the data array pointers for gridpoint fields (GAUX)
!      - %IGT1(:)  : the data array pointers for spectrally fitted fields : 
!         (0) : pointer after spectral fit (GT0)
!         (1) : main field pointer before spectral fit (GT1)
!         (2) : secondary field pointer (if any) before spectral fit (GT1)
!      - %IGFP : the data array pointers for horizontally interpolated fields (DYNFP)
!      - %ISET : the processor (V-)set number for each level of each field
!      - %LLXR : .TRUE. if the field is an auxilary one (not to be written out to file)
!      - %ILOC : the location of the field in the local V-set spectral array
!      - %ISPD : the number of arrays the field is spread over (for stretching only)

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
!    Ryad El Khatib *METEO-FRANCE* thanks to Mike Fisher *ECMWF*

! Modifications :
! -------------
! Original : 2000-08-18
! R. El Khatib : 01-03-28 Redefinition of %ILED
! R. El Khatib : 03-02-05 Split module into fullpos_types + TYPE_FPRQDYN
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!-----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC TYPE_FPRQDYN      ,ALLOCATE_FPRQDYN, DEALLOCATE_FPRQDYN, &
 & ALLOCATED_FPRQDYN ,INQUIRE_FPRQDYN  

TYPE TYPE_FPRQDYN
LOGICAL,   POINTER :: LL(:)
LOGICAL,   POINTER :: LLXR(:)
INTEGER(KIND=JPIM), POINTER :: ISF(:)
INTEGER(KIND=JPIM), POINTER :: ISKP(:)
INTEGER(KIND=JPIM), POINTER :: ILED(:)
INTEGER(KIND=JPIM), POINTER :: ILEV(:)
INTEGER(KIND=JPIM), POINTER :: ILVP(:,:)
INTEGER(KIND=JPIM), POINTER :: IDOM(:,:)
INTEGER(KIND=JPIM), POINTER :: IDMP(:,:,:)
INTEGER(KIND=JPIM), POINTER :: IGPX(:)
INTEGER(KIND=JPIM), POINTER :: IGT1(:,:)
INTEGER(KIND=JPIM), POINTER :: IGFP(:)
INTEGER(KIND=JPIM), POINTER :: ISET(:,:)
INTEGER(KIND=JPIM), POINTER :: ILOC(:,:)
INTEGER(KIND=JPIM), POINTER :: ISPD(:,:)
END TYPE TYPE_FPRQDYN

!-----------------------------------------------------------------------------

CONTAINS

SUBROUTINE ALLOCATE_FPRQDYN(PTYPE,KDOM,KLEV,KDIM)

TYPE(TYPE_FPRQDYN) :: PTYPE
INTEGER(KIND=JPIM),          INTENT(IN) :: KLEV, KDOM, KDIM 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! KDOM : number of subdomains
! KLEV : number of levels
! KDIM : number of fields

IF (LHOOK) CALL DR_HOOK('TYPE_FPRQDYNS:ALLOCATE_FPRQDYN',0,ZHOOK_HANDLE)
IF (ALLOCATED_FPRQDYN(PTYPE)) CALL DEALLOCATE_FPRQDYN(PTYPE)

ALLOCATE(PTYPE%LL(KDIM))
ALLOCATE(PTYPE%LLXR(KDIM))
ALLOCATE(PTYPE%ISF(KDIM))
ALLOCATE(PTYPE%ISKP(KDIM))
ALLOCATE(PTYPE%ILED(KDIM))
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
IF (LHOOK) CALL DR_HOOK('TYPE_FPRQDYNS:ALLOCATE_FPRQDYN',1,ZHOOK_HANDLE)

END SUBROUTINE ALLOCATE_FPRQDYN

SUBROUTINE DEALLOCATE_FPRQDYN(PTYPE)

TYPE(TYPE_FPRQDYN) :: PTYPE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('TYPE_FPRQDYNS:DEALLOCATE_FPRQDYN',0,ZHOOK_HANDLE)
DEALLOCATE(PTYPE%LL)
DEALLOCATE(PTYPE%LLXR)
DEALLOCATE(PTYPE%ISF)
DEALLOCATE(PTYPE%ISKP)
DEALLOCATE(PTYPE%ILED)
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
IF (LHOOK) CALL DR_HOOK('TYPE_FPRQDYNS:DEALLOCATE_FPRQDYN',1,ZHOOK_HANDLE)

END SUBROUTINE DEALLOCATE_FPRQDYN

LOGICAL FUNCTION ALLOCATED_FPRQDYN(PTYPE)

TYPE(TYPE_FPRQDYN), INTENT(IN) :: PTYPE 

ALLOCATED_FPRQDYN = &
 & ASSOCIATED(PTYPE%LL  ).AND. &
 & ASSOCIATED(PTYPE%LLXR).AND. &
 & ASSOCIATED(PTYPE%ISF ).AND. &
 & ASSOCIATED(PTYPE%ISKP).AND. &
 & ASSOCIATED(PTYPE%ILED).AND. &
 & ASSOCIATED(PTYPE%ILEV).AND. &
 & ASSOCIATED(PTYPE%ILVP).AND. &
 & ASSOCIATED(PTYPE%IDOM).AND. &
 & ASSOCIATED(PTYPE%IDMP).AND. &
 & ASSOCIATED(PTYPE%IGPX).AND. &
 & ASSOCIATED(PTYPE%IGT1).AND. &
 & ASSOCIATED(PTYPE%IGFP).AND. &
 & ASSOCIATED(PTYPE%ISET).AND. &
 & ASSOCIATED(PTYPE%ILOC).AND. &
 & ASSOCIATED(PTYPE%ISPD)  

END FUNCTION ALLOCATED_FPRQDYN

SUBROUTINE INQUIRE_FPRQDYN(YD_PTYPE,CDNAME,KULOUT)

! PTYPE  : structure variable
! CDNAME : structure name
! KULOUT : output logical unit number

TYPE(TYPE_FPRQDYN), INTENT(IN) :: YD_PTYPE
CHARACTER(LEN=*),   INTENT(IN) :: CDNAME
INTEGER(KIND=JPIM),          INTENT(IN) :: KULOUT

! CLFMT  : format for output

CHARACTER(LEN=36) :: CLFMT
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('TYPE_FPRQDYNS:INQUIRE_FPRQDYN',0,ZHOOK_HANDLE)
CLFMT='(1X,''ARRAY '',A,A7,'' ALLOCATED '',8I8)'

WRITE(KULOUT,CLFMT) CDNAME,'%LL    ',SIZE(YD_PTYPE%LL  ),SHAPE(YD_PTYPE%LL  )
WRITE(KULOUT,CLFMT) CDNAME,'%LLXR  ',SIZE(YD_PTYPE%LLXR),SHAPE(YD_PTYPE%LLXR)
WRITE(KULOUT,CLFMT) CDNAME,'%ISF   ',SIZE(YD_PTYPE%ISF) ,SHAPE(YD_PTYPE%ISF )
WRITE(KULOUT,CLFMT) CDNAME,'%ISKP  ',SIZE(YD_PTYPE%ISKP),SHAPE(YD_PTYPE%ISKP)
WRITE(KULOUT,CLFMT) CDNAME,'%ILED  ',SIZE(YD_PTYPE%ILED),SHAPE(YD_PTYPE%ILED)
WRITE(KULOUT,CLFMT) CDNAME,'%ILEV  ',SIZE(YD_PTYPE%ILEV),SHAPE(YD_PTYPE%ILEV)
WRITE(KULOUT,CLFMT) CDNAME,'%ILVP  ',SIZE(YD_PTYPE%ILVP),SHAPE(YD_PTYPE%ILVP)
WRITE(KULOUT,CLFMT) CDNAME,'%IDOM  ',SIZE(YD_PTYPE%IDOM),SHAPE(YD_PTYPE%IDOM)
WRITE(KULOUT,CLFMT) CDNAME,'%IDMP  ',SIZE(YD_PTYPE%IDMP),SHAPE(YD_PTYPE%IDMP)
WRITE(KULOUT,CLFMT) CDNAME,'%IGPX  ',SIZE(YD_PTYPE%IGPX),SHAPE(YD_PTYPE%IGPX)
WRITE(KULOUT,CLFMT) CDNAME,'%IGT1  ',SIZE(YD_PTYPE%IGT1),SHAPE(YD_PTYPE%IGT1)
WRITE(KULOUT,CLFMT) CDNAME,'%IGFP  ',SIZE(YD_PTYPE%IGFP),SHAPE(YD_PTYPE%IGFP)
WRITE(KULOUT,CLFMT) CDNAME,'%ISET  ',SIZE(YD_PTYPE%ISET),SHAPE(YD_PTYPE%ISET)
WRITE(KULOUT,CLFMT) CDNAME,'%ILOC  ',SIZE(YD_PTYPE%ILOC),SHAPE(YD_PTYPE%ILOC)
WRITE(KULOUT,CLFMT) CDNAME,'%ISPD  ',SIZE(YD_PTYPE%ISPD),SHAPE(YD_PTYPE%ISPD)
IF (LHOOK) CALL DR_HOOK('TYPE_FPRQDYNS:INQUIRE_FPRQDYN',1,ZHOOK_HANDLE)

END SUBROUTINE INQUIRE_FPRQDYN

END MODULE TYPE_FPRQDYNS
