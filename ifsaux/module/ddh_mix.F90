!     ##################
      MODULE DDH_MIX
!     ##################


!!    PURPOSE
!!    -------
!       module for type structure in  DDH  

!!**  IMPLICIT ARGUMENTS
!!    ------------------

!!    AUTHOR
!!    ------
!!	O.Riviere   *Meteo France*
!-------------------------------------------------------------------------------


USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK,ONLY : LHOOK,DR_HOOK
USE YOMLUN_IFSAUX,ONLY: NULOUT

IMPLICIT NONE

SAVE


!*       1.   TYPE DEFINITION


TYPE DDHFLEX
  CHARACTER(LEN=11)::CNAME !name of field 
  CHARACTER(LEN=1)::CFLUX !'F' if flux 'V' if variable 'T' if tendency
  CHARACTER(LEN=3)::CMOD  ! 'ARP','ARO': name of model
  LOGICAL:: LKDDH !TRUE if to be stored into DDH
  
! rfield has to be a pointer because allocatable not allowed in structure type
  REAL(KIND=JPRB),DIMENSION(:,:),POINTER:: RFIELD  ! value of retrieved field
  INTEGER(KIND=JPIM):: NFIELDIND! position of flux in ddh array 
END TYPE DDHFLEX


!*       2.   DECLARATIONS

REAL(KIND=JPRB),DIMENSION(:,:,:),ALLOCATABLE,TARGET::RDDH_FIELD
! ddh_field is the target of rfield
 
TYPE(DDHFLEX),ALLOCATABLE,DIMENSION(:):: RDDH_DESCR ! array of several structure type
INTEGER(KIND=JPIM):: NFLEVGDDH=0   ! number of processed field
INTEGER(KIND=JPIM):: NPROMADDH=0   ! number of processed field
INTEGER(KIND=JPIM):: NFIELDDDH=0   ! number of processed field
INTEGER(KIND=JPIM):: NTOTFIELD=0 !nb of fields in structure
INTEGER(KIND=JPIM):: NTOTVAR=0 ! nb of var. in structure
INTEGER(KIND=JPIM):: NTOTFSL=0 ! nb of SL fields. in structure
LOGICAL,DIMENSION(:),ALLOCATABLE:: LMASKDDH ! mask for operations in ddh operators
CHARACTER(LEN=13)::CNAMEINI ! name of first field                                           
LOGICAL:: LALLOC=.FALSE.  !if TRUE allocation of arrrays completed 


REAL(KIND=JPRB),DIMENSION(:,:,:),ALLOCATABLE,TARGET::RDDHSURF_FIELD
! surface ddh_field is the target of rfield
TYPE(DDHFLEX),ALLOCATABLE,DIMENSION(:):: RDDHSURF_DESCR ! array of several structure type
INTEGER(KIND=JPIM):: NSURFDDH=0   ! number of processed surface field
INTEGER(KIND=JPIM):: NTOTSURF=0 !nb of surface fields in structure
INTEGER(KIND=JPIM):: NTOTSVAR=0 ! nb of surface var. in structure
INTEGER(KIND=JPIM):: NTOTSVFS=0 ! nb of surface free style var. in structure
LOGICAL,DIMENSION(:),ALLOCATABLE:: LMASKDDHVAS ! mask for operations in ddh operators
LOGICAL,DIMENSION(:),ALLOCATABLE:: LMASKDDHVFS ! mask for operations in ddh operators
LOGICAL,DIMENSION(:),ALLOCATABLE:: LMASKDDHSURF ! mask for operations in ddh operators
CHARACTER(LEN=13)::CNAMESURFINI ! name of first surface field 
LOGICAL:: LALLOCSURF=.FALSE.  !if TRUE allocation of arrrays completed


CONTAINS

!-----------------------------------------------
!*       3.   SUBROUTINES
!-----------------------------------------------

!-----------------------------------------------
! SUBROUTINE ADD_FIELD_3D
! allocates on the fly the flexible DDH structure
! during first time step and then stores the 
! velues of retrieved fields into it
! PMAT= Value of field to retrieve 
! CDNAME= Name of field
! CDFLUX='F','V','T' if flux,variable or tendency
! LDINST=TRUE if instantaneous field
! LDDH=TRUE if field to be stored into ddh files


SUBROUTINE ADD_FIELD_3D(PMAT,CDNAME,CDFLUX,CDMOD,LDINST,LDDH,LDSLFD)
REAL(KIND=JPRB),DIMENSION(:,:),INTENT(IN) :: PMAT
CHARACTER(LEN=*),INTENT(IN)::CDNAME
CHARACTER(LEN=1),INTENT(IN):: CDFLUX                                         
CHARACTER(LEN=3),INTENT(IN):: CDMOD 
LOGICAL,INTENT(IN)::LDINST,LDDH                                    
LOGICAL,OPTIONAL,INTENT(IN)::LDSLFD     
REAL(KIND=JPRB),DIMENSION(:,:,:),ALLOCATABLE::ZDDH_FIELD_BKP
INTEGER(KIND=JPIM)::IDIM1,IDIM2,IDIM3,ITEST
TYPE(DDHFLEX),ALLOCATABLE,DIMENSION(:):: YLDDH_DESCR_BKP                                             
LOGICAL::LLSLFD

#include "abor1.intfb.h"

!IF (LHOOK) CALL DR_HOOK('ADD_FIELD_3D',0,ZHOOK_HANDLE)

IF (PRESENT(LDSLFD)) THEN
  LLSLFD=LDSLFD
ELSE
  LLSLFD=.FALSE.
ENDIF


IF(LALLOC) THEN
  ITEST=NFIELDDDH+1
  IF(NFIELDDDH==NTOTFIELD) ITEST=NFIELDDDH+1-NTOTFIELD
  IF(CDNAME /= RDDH_DESCR(ITEST)%CNAME) THEN
    WRITE(NULOUT,*) 'PB NOMS ADD_FIELD3D ',CDNAME,' vs ',RDDH_DESCR(ITEST)%CNAME
    CALL ABOR1('ADD_FIELD_3D')
  ENDIF
ENDIF

IF(.NOT.LALLOC) THEN
  IF (CNAMEINI == CDNAME) THEN
    LALLOC=.TRUE.
  ENDIF
ENDIF
   
IF (LALLOC .AND. NFIELDDDH == NTOTFIELD) THEN
  NFIELDDDH=NFIELDDDH-NTOTFIELD       
  RDDH_FIELD(:,:,:)=0.0
ENDIF

        
        
IDIM1=NPROMADDH

IDIM2=NFLEVGDDH+1! arrays are stored on (nflevg+1) levels
                 ! with eventually last level equal to zero
                 ! for tendencies and variables

        
IF (.NOT.LALLOC) THEN ! (re-)allocation of arrays
  NTOTFIELD=NTOTFIELD+1 !updates total number of fields                                         
  IF(CDFLUX=='V') NTOTVAR=NTOTVAR+1 
  IF(LLSLFD) NTOTFSL=NTOTFSL+1
  
  IF (NFIELDDDH == 0)  THEN
    ALLOCATE(RDDH_DESCR(1))                                    
  
    
    ALLOCATE(RDDH_FIELD(IDIM1,IDIM2,1))
    RDDH_FIELD(:,:,:)=0.
    CNAMEINI=CDNAME ! stores name of first field                                     
    IDIM3=0

  ELSE !NFIELDDDH=0                                         
        ! add a field to rddh_descr
    ALLOCATE(YLDDH_DESCR_BKP(NFIELDDDH))
    YLDDH_DESCR_BKP=RDDH_DESCR
    DEALLOCATE(RDDH_DESCR)
    ALLOCATE(RDDH_DESCR(NFIELDDDH+1))
    RDDH_DESCR(1:NFIELDDDH)=YLDDH_DESCR_BKP(1:NFIELDDDH)
    DEALLOCATE(YLDDH_DESCR_BKP)
    
    IDIM3=SIZE(RDDH_FIELD,3) 
    ! reallocation of rddh_field in order to increase dimension
    ALLOCATE(ZDDH_FIELD_BKP(IDIM1,IDIM2,IDIM3))
    ZDDH_FIELD_BKP=RDDH_FIELD ! temporary bkp of rddh_field 
    DEALLOCATE(RDDH_FIELD)
    ALLOCATE(RDDH_FIELD(IDIM1,IDIM2,IDIM3+1)) !one field added 
    RDDH_FIELD(:,:,:)=0.0
    RDDH_FIELD(1:IDIM1,1:IDIM2,1:IDIM3)=ZDDH_FIELD_BKP(1:IDIM1,1:IDIM2,1:IDIM3) 
    DEALLOCATE(ZDDH_FIELD_BKP)                                            
        
  ENDIF !NFIELDDDH=0
  
  IF (CDFLUX =='F') THEN 
    RDDH_FIELD(1:SIZE(PMAT,1),1:IDIM2,IDIM3+1)=PMAT(1:SIZE(PMAT,1),1:IDIM2) !stores new flux
  ELSE   
    RDDH_FIELD(1:SIZE(PMAT,1),1:IDIM2-1,IDIM3+1)=PMAT(1:SIZE(PMAT,1),1:IDIM2-1) !stores new tend/var
    RDDH_FIELD(1:SIZE(PMAT,1),IDIM2,IDIM3+1)=0.0
  ENDIF

  ! stores new attributes
  RDDH_DESCR(NFIELDDDH+1)%CNAME=CDNAME                    
  RDDH_DESCR(NFIELDDDH+1)%CMOD=CDMOD
  RDDH_DESCR(NFIELDDDH+1)%CFLUX=CDFLUX
  RDDH_DESCR(NFIELDDDH+1)%LKDDH=LDDH

  ALLOCATE(RDDH_DESCR(NFIELDDDH+1)%RFIELD(IDIM1,IDIM2))                                                     
  RDDH_DESCR(NFIELDDDH+1)%RFIELD=> RDDH_FIELD(1:IDIM1,1:IDIM2,IDIM3+1)        
  RDDH_DESCR(NFIELDDDH+1)%NFIELDIND=NFIELDDDH+1        

ELSE 
                
!-------------------------------


  IF (CDFLUX =='F') THEN 
    RDDH_FIELD(1:SIZE(PMAT,1),1:SIZE(RDDH_FIELD,2),NFIELDDDH+1)=PMAT(1:SIZE(PMAT,1),1:SIZE(RDDH_FIELD,2))     
  ELSE
    RDDH_FIELD(1:SIZE(PMAT,1),1:SIZE(RDDH_FIELD,2)-1,NFIELDDDH+1)=PMAT(1:SIZE(PMAT,1),1:SIZE(RDDH_FIELD,2)-1) 
    RDDH_FIELD(1:SIZE(PMAT,1),SIZE(RDDH_FIELD,2),NFIELDDDH+1)=0.0
  ENDIF
        
  RDDH_DESCR(NFIELDDDH+1)%RFIELD => RDDH_FIELD(:,:,NFIELDDDH+1)        

ENDIF



NFIELDDDH=NFIELDDDH+1                                             

!IF (LHOOK) CALL DR_HOOK('ADD_FIELD_3D',1,ZHOOK_HANDLE)

END SUBROUTINE ADD_FIELD_3D




!-*-------------------------------------------------------------------------------

!-----------------------------------------------
! SUBROUTINE ADD_FIELD_2D
! allocates on the fly the flexible DDH structure
! during first time step and then stores the 
! velues of retrieved fields into it
! PMAT= Value of field to retrieve 
! CDNAME= Name of field
! CDFLUX='F','V','S' if flux,variable or tendency
! LDINST=TRUE if instantaneous field
! LDDH=TRUE if field to be stored into ddh files


SUBROUTINE ADD_FIELD_2D(PMAT,CDNAME,CDFLUX,CDMOD,LDINST,LDDH)
REAL(KIND=JPRB),DIMENSION(:),INTENT(IN) :: PMAT
CHARACTER(LEN=*),INTENT(IN)::CDNAME
CHARACTER(LEN=1),INTENT(IN):: CDFLUX
CHARACTER(LEN=3),INTENT(IN):: CDMOD
LOGICAL,INTENT(IN)::LDINST,LDDH
REAL(KIND=JPRB),DIMENSION(:,:,:),ALLOCATABLE::ZSDDH_FIELD_BKP
INTEGER(KIND=JPIM)::IDIM1,IDIM2,IDIM3,ITEST
TYPE(DDHFLEX),ALLOCATABLE,DIMENSION(:):: YSLDDH_DESCR_BKP

#include "abor1.intfb.h"

IF(LALLOCSURF) THEN
  ITEST=NSURFDDH+1
  IF(NSURFDDH==NTOTSURF) ITEST=NSURFDDH+1-NTOTSURF
  IF(CDNAME /= RDDHSURF_DESCR(ITEST)%CNAME) THEN
    WRITE(NULOUT,*) 'PB NOMS ADD_FIELD2D ',CDNAME,' vs ',RDDHSURF_DESCR(ITEST)%CNAME
    CALL ABOR1('ADD_FIELD_2D')
  ENDIF
ENDIF

IF(.NOT.LALLOCSURF) THEN
  IF (CNAMESURFINI == CDNAME) THEN
    LALLOCSURF=.TRUE.
  ENDIF
ENDIF

IF (LALLOCSURF .AND. NSURFDDH == NTOTSURF) THEN
  NSURFDDH=NSURFDDH-NTOTSURF
  RDDHSURF_FIELD(:,:,:)=0.0
ENDIF

IDIM1=NPROMADDH

IDIM2=1          ! arrays are stored on surface level


IF (.NOT.LALLOCSURF) THEN ! (re-)allocation of arrays
  NTOTSURF=NTOTSURF+1 !updates total number of fields                                         
  IF(CDFLUX=='V') NTOTSVAR=NTOTSVAR+1
  IF(CDFLUX=='S') NTOTSVFS=NTOTSVFS+1

  IF (NSURFDDH == 0)  THEN
    
    ALLOCATE(RDDHSURF_DESCR(1))
    ALLOCATE(RDDHSURF_FIELD(IDIM1,IDIM2,1))
    RDDHSURF_FIELD(:,:,:)=0.
    CNAMESURFINI=CDNAME ! stores name of first field                                     
    IDIM3=0
 
  ELSE !NSURFDDH=0             
 
    ! add a field to rddh_descr
    ALLOCATE(YSLDDH_DESCR_BKP(NSURFDDH))
    YSLDDH_DESCR_BKP=RDDHSURF_DESCR
    DEALLOCATE(RDDHSURF_DESCR)
    ALLOCATE(RDDHSURF_DESCR(NSURFDDH+1))
    RDDHSURF_DESCR(1:NSURFDDH)=YSLDDH_DESCR_BKP(1:NSURFDDH)
    DEALLOCATE(YSLDDH_DESCR_BKP)

    IDIM3=SIZE(RDDHSURF_FIELD,3)
    ! reallocation of rddh_field in order to increase dimension
    ALLOCATE(ZSDDH_FIELD_BKP(IDIM1,IDIM2,IDIM3))
    ZSDDH_FIELD_BKP=RDDHSURF_FIELD ! temporary bkp of rddh_field 
    DEALLOCATE(RDDHSURF_FIELD)
    ALLOCATE(RDDHSURF_FIELD(IDIM1,IDIM2,IDIM3+1)) !one field added 
    RDDHSURF_FIELD(:,:,:)=0.0
    RDDHSURF_FIELD(1:IDIM1,1:IDIM2,1:IDIM3)=ZSDDH_FIELD_BKP(1:IDIM1,1:IDIM2,1:IDIM3)
    DEALLOCATE(ZSDDH_FIELD_BKP)

  ENDIF !NSURFDDH=0

  RDDHSURF_FIELD(1:SIZE(PMAT,1),1,IDIM3+1)=PMAT(1:SIZE(PMAT,1)) !stores new flux

  ! stores new attributes
  RDDHSURF_DESCR(NSURFDDH+1)%CNAME=CDNAME
  RDDHSURF_DESCR(NSURFDDH+1)%CMOD=CDMOD
  RDDHSURF_DESCR(NSURFDDH+1)%CFLUX=CDFLUX
  RDDHSURF_DESCR(NSURFDDH+1)%LKDDH=LDDH

  ALLOCATE(RDDHSURF_DESCR(NSURFDDH+1)%RFIELD(IDIM1,IDIM2))
  RDDHSURF_DESCR(NSURFDDH+1)%RFIELD=> RDDHSURF_FIELD(1:IDIM1,1:IDIM2,IDIM3+1)
  RDDHSURF_DESCR(NSURFDDH+1)%NFIELDIND=NSURFDDH+1

ELSE

!-------------------------------

  RDDHSURF_FIELD(1:SIZE(PMAT,1),1,NSURFDDH+1)=PMAT(1:SIZE(PMAT,1))
  RDDHSURF_DESCR(NSURFDDH+1)%RFIELD => RDDHSURF_FIELD(:,:,NSURFDDH+1)

ENDIF

NSURFDDH=NSURFDDH+1

END SUBROUTINE ADD_FIELD_2D



!-*------------------------------------------
! INITIALISE ET DESALLOUE LES STRUCTURES DDH

SUBROUTINE RESET_DDHFLEX
  
!IF (LHOOK) CALL DR_HOOK('RESET_DDHFLEX',0,ZHOOK_HANDLE)
IF(ALLOCATED(RDDH_DESCR)) DEALLOCATE(RDDH_DESCR)
IF(ALLOCATED(RDDH_FIELD)) DEALLOCATE(RDDH_FIELD)
NFIELDDDH=0
NTOTFIELD=0
NTOTVAR=0
NTOTFSL=0
CNAMEINI='XXXXXXXXX'
LALLOC=.FALSE.

IF(ALLOCATED(RDDHSURF_DESCR)) DEALLOCATE(RDDHSURF_DESCR)
IF(ALLOCATED(RDDHSURF_FIELD)) DEALLOCATE(RDDHSURF_FIELD)
NSURFDDH=0
NTOTSURF=0
NTOTSVAR=0
NTOTSVFS=0
CNAMESURFINI='XXXXXXXXX'
LALLOCSURF=.FALSE.

!IF (LHOOK) CALL DR_HOOK('RESET_DDH_FLEX',1,ZHOOK_HANDLE)
  
END SUBROUTINE RESET_DDHFLEX


!------------------------------------------------      
! creates the mask needed for computation on DDH ARRAYS
! mask has same dimension than pddhcv in ppsydh
! namely (nflevg+1)*(ndhcvsu+ndhvv)
! or (nflevg+1)*(ntotfield+ntotvar) within new struct.

SUBROUTINE MK_MASK
INTEGER(KIND=JPIM)::JFIELD

ALLOCATE(LMASKDDH((NTOTFIELD+NTOTVAR)*(NFLEVGDDH+1)))
LMASKDDH(:)=.FALSE.
DO JFIELD=1,NTOTFIELD
  IF(RDDH_DESCR(JFIELD)%CFLUX=='V') THEN
    LMASKDDH((JFIELD-1)*(NFLEVGDDH+1)+1:JFIELD*(NFLEVGDDH+1))=.TRUE.
  ENDIF
ENDDO

! variables at initial time  
LMASKDDH(NTOTFIELD*(NFLEVGDDH+1)+1:(NTOTFIELD+NTOTVAR)*(NFLEVGDDH+1))=.TRUE.  

END SUBROUTINE MK_MASK 



!------------------------------------------------      
! creates the mask needed for computation on DDH ARRAYS
! mask has same dimension than pddhcv in ppsydh namely 
! (ndhcssu+ndhvs)or(ntotsurf+ntotsvar) within new struct.

SUBROUTINE MK_MASKSURF
INTEGER(KIND=JPIM)::JFIELD

! 2D surface fields
ALLOCATE(LMASKDDHVAS(NTOTSURF))
ALLOCATE(LMASKDDHVFS(NTOTSURF))
ALLOCATE(LMASKDDHSURF(NTOTSURF+NTOTSVAR))
LMASKDDHVAS(:)=.FALSE.
LMASKDDHVFS(:)=.FALSE.
LMASKDDHSURF(:)=.FALSE.
DO JFIELD=1,NTOTSURF
  IF(RDDHSURF_DESCR(JFIELD)%CFLUX=='V') THEN
    LMASKDDHVAS(JFIELD)=.TRUE.
  ENDIF
  IF(RDDHSURF_DESCR(JFIELD)%CFLUX=='S') THEN
    LMASKDDHVFS(JFIELD)=.TRUE.
  ENDIF
  LMASKDDHSURF(JFIELD)=LMASKDDHVAS(JFIELD).OR.LMASKDDHVFS(JFIELD)
ENDDO

! surface variables at initial time  
LMASKDDHSURF(NTOTSURF+1:NTOTSURF+NTOTSVAR)=.TRUE.

END SUBROUTINE MK_MASKSURF



!*----------------------------
!stores nlon,nflevg into module

SUBROUTINE SUDDHFLEX(KPROMA,KLEV)
INTEGER(KIND=JPIM)::KPROMA,KLEV

NFLEVGDDH=KLEV
NPROMADDH=KPROMA

END SUBROUTINE SUDDHFLEX
!------------------------------------------------      
END MODULE DDH_MIX

