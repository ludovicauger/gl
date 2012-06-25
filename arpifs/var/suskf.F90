subroutine suskf

!-----------------------------------------------------------------------
!   SUSKF - Setup for the Simplified Kalman Filter

!   Purpose.
!   -------- 

!   Interface.
!   ----------
!      CALL SUSKF

!   Externals.
!   ----------

!   Reference.
!   ----------
!       None yet!

!   Author.
!   -------
!       Mike Fisher  *ECMWF*

!   Modifications.
!   --------------
!     16-Jan-1997   Original   
!     06-Aug-2002   Y.Tremolet :  Use control_vectors.
!     01-Oct-2003   M.Hamrud   :  CY28 Cleaning
!     10-Jan-2004   M.Hamrud   :  CY28R1 Cleaning
!   END MODIFICATIONS
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMSP    , ONLY : SPVOR    ,SPDIV   ,SPGFL
USE YOMLAP   , ONLY : NASM0    ,MYMS
USE YOMCVA   , ONLY : YSCALP , YSCALPSQRT
USE YOMJG    , ONLY : JB_STRUCT, TYPE_SKF_CONFIG
                                ! CONFIG%LSUBBG   ,CONFIG%LSPFCE, SKFCONF%LSKF,
                                ! SKFCONF%LWRISKF  ,SKFCONF%NSKFVECS ,
                                ! SKFCONF%NWRISKF  ,SKFDATA%YSKFROT,
                                ! SKFDATA%YSKFMAT   ,
                                ! SKFDATA%SKFSUBMAT,
                                ! SKFCONF%CINSKFY  ,SKFCONF%CINSKFZ  ,
                                ! SKFCONF%LROKF, SKFCONF%CINCOVARX,
                                ! SKFCONF%CINCOVARY, SKFCONF%COUTCOVARZ,
                                ! SKFCONF%NCOVARVECS, SKFCONF%L_SCALE_Y  
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMDYN   , ONLY : TSTEP
USE YOMOP    , ONLY : CFNSKFY  ,CFNSKFZ
USE YOMMSC   , ONLY : N_DEFAULT_REAL_KIND, N_DOUBLE_KIND
USE CONTROL_VECTORS_COMM_MOD, ONLY: SET_CVSECTION, ALLGATHER_CVSECTION, &
                              & GET_CVINDEX
USE CONTROL_VECTORS

IMPLICIT NONE

REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:,:) :: zU,zmat
REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:)   :: zlam,zwork1,zwork2
TYPE(control_vector), ALLOCATABLE :: YL_ZZVECS(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: jndx(:)
CHARACTER (LEN = 16) ::  clfile
INTEGER(KIND=JPIM) :: ji,jj,jvec,itries,jtry,info
REAL(KIND=JPRB) :: zritz,zps,zalpha,zzps
LOGICAL :: llspfce
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "cain.intfb.h"
#include "cainin.intfb.h"
#include "chavar.intfb.h"
#include "chavarinad.intfb.h"
#include "posnam.intfb.h"
#include "readvec.intfb.h"

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!       1. Set default values

IF (LHOOK) CALL DR_HOOK('SUSKF',0,ZHOOK_HANDLE)
JB_STRUCT%SKFCONF%LSKF     =.false.
JB_STRUCT%SKFCONF%L_SCALE_Y = .false.
JB_STRUCT%SKFCONF%LROKF    =.false.
JB_STRUCT%SKFCONF%LWRISKF  =.false.
JB_STRUCT%SKFCONF%NSKFVECS =10
JB_STRUCT%SKFCONF%NWRISKF  = 6*3600/TSTEP
JB_STRUCT%SKFCONF%NCOVARVECS=0
JB_STRUCT%SKFCONF%CINSKFY  = CFNSKFY
JB_STRUCT%SKFCONF%CINSKFZ  = CFNSKFZ
JB_STRUCT%SKFCONF%CINCOVARX = 'inputx'
JB_STRUCT%SKFCONF%CINCOVARY = 'inputy'
JB_STRUCT%SKFCONF%COUTCOVARZ = 'outptz'

JB_STRUCT%SKFDATA%LTWSKFY = .false.
JB_STRUCT%SKFDATA%LTWSKFZ = .false.
JB_STRUCT%SKFDATA%MSKFVEC = 0

!       2. Read the Namelist

CALL READ_NAMSKF (JB_STRUCT%SKFCONF,NULNAM)
CALL WRITE_NAMSKF (JB_STRUCT%SKFCONF,NULOUT)

IF (.not.JB_STRUCT%SKFCONF%LSKF) THEN
  IF(LHOOK)CALL DR_HOOK('SUSKF',1,ZHOOK_HANDLE)
  RETURN
ENDIF

WRITE (NULOUT,'(//'' Simplified Kalman Filter''/' //&
 & ''' ------------------------''/)')  

!       3. Allocate Arrays

ALLOCATE (JB_STRUCT%SKFDATA%YSKFMAT(JB_STRUCT%SKFCONF%NSKFVECS))
ALLOCATE (JB_STRUCT%SKFDATA%YSKFROT(JB_STRUCT%SKFCONF%NSKFVECS))
DO JJ=1,JB_STRUCT%SKFCONF%NSKFVECS
  CALL ALLOCATE_CTLVEC(JB_STRUCT%SKFDATA%YSKFMAT(JJ))
  CALL ALLOCATE_CTLVEC(JB_STRUCT%SKFDATA%YSKFROT(JJ))
ENDDO
ALLOCATE (JB_STRUCT%SKFDATA%SKFSUBMAT(JB_STRUCT%SKFCONF%NSKFVECS,JB_STRUCT%SKFCONF%NSKFVECS))

ALLOCATE (YL_ZZVECS(JB_STRUCT%SKFCONF%NSKFVECS))
DO jvec=1,JB_STRUCT%SKFCONF%NSKFVECS
  CALL ALLOCATE_CTLVEC(YL_ZZVECS(jvec))
ENDDO
ALLOCATE (zU     (JB_STRUCT%SKFCONF%NSKFVECS,JB_STRUCT%SKFCONF%NSKFVECS))
ALLOCATE (zmat   (JB_STRUCT%SKFCONF%NSKFVECS,JB_STRUCT%SKFCONF%NSKFVECS))
ALLOCATE (zlam   (JB_STRUCT%SKFCONF%NSKFVECS))
ALLOCATE (zwork1 (JB_STRUCT%SKFCONF%NSKFVECS))
ALLOCATE (zwork2 (JB_STRUCT%SKFCONF%NSKFVECS))

JB_STRUCT%JB_DATA%LSUBBG = .false.
LLSPFCE= JB_STRUCT%CONFIG%LSPFCE
JB_STRUCT%CONFIG%LSPFCE = .true.

ALLOCATE(JNDX(JB_STRUCT%SKFDATA%YSKFROT(1)%NSIZEL))
CALL GET_CVINDEX(JB_STRUCT%SKFDATA%YSKFROT(1), jndx)

!       4. read vectors and eigenvalues and apply the change of variable
!          (to Euclidean control space)

do jvec=1,JB_STRUCT%SKFCONF%NSKFVECS
  JB_STRUCT%SKFCONF%LSKF   = .true.
  clfile = JB_STRUCT%SKFCONF%CINSKFY
  write(clfile(7:9),'(I3.3)') jvec
  call readvec (clfile,zritz)

  if (JB_STRUCT%SKFCONF%L_SCALE_Y) then
    zlam(jvec) = zritz
  else
    zlam(jvec) = 1.0_JPRB
  endif

  SPGFL(:,:,:) = 0.0_JPRB

  JB_STRUCT%SKFCONF%LSKF   = .false.
  call CHAVAR (JB_STRUCT%SKFDATA%YSKFROT(jvec))

  JB_STRUCT%SKFDATA%YSKFROT(jvec)%data = JB_STRUCT%SKFDATA%YSKFROT(jvec)%data * YSCALPSQRT%data
  call CAIN (JB_STRUCT%SKFDATA%YSKFROT(jvec))
  if (ANY(MYMS(:)==0)) then
    SPVOR(:,NASM0(0)) = 0.0_JPRB
    SPDIV(:,NASM0(0)) = 0.0_JPRB
  endif
  call CAININ (JB_STRUCT%SKFDATA%YSKFROT(jvec))
  IF (JB_STRUCT%SKFDATA%YSKFROT(jvec)%nmoderr>0) JB_STRUCT%SKFDATA%YSKFROT(jvec)%moderr(:) = 0.0_JPRB
  IF (JB_STRUCT%SKFDATA%YSKFROT(jvec)%ltovscv  ) JB_STRUCT%SKFDATA%YSKFROT(jvec)%tovscv(:) = 0.0_JPRB
  IF (JB_STRUCT%SKFDATA%YSKFROT(jvec)%lam1d    ) JB_STRUCT%SKFDATA%YSKFROT(jvec)%lamcv(:)  = 0.0_JPRB
  IF (JB_STRUCT%SKFDATA%YSKFROT(jvec)%npara>0  ) JB_STRUCT%SKFDATA%YSKFROT(jvec)%params(:) = 0.0_JPRB

  JB_STRUCT%SKFCONF%LSKF   = .true.
  clfile = JB_STRUCT%SKFCONF%CINSKFZ
  write(clfile(7:9),'(I3.3)') jvec
  call readvec (clfile)
  SPGFL(:,:,:) = 0.0_JPRB

  JB_STRUCT%SKFCONF%LSKF   = .false.
  call CAININ (YL_ZZVECS(jvec))
  WHERE (YSCALP%data(:) /= 0.0_JPRB )
    YL_ZZVECS(jvec)%data(:) = YL_ZZVECS(jvec)%data(:) /YSCALP%data(:) /zlam(jvec)
  ELSEWHERE
    YL_ZZVECS(jvec)%data(:) = 0.0_JPRB
  ENDWHERE
  call CAIN (YL_ZZVECS(jvec))
  YL_ZZVECS(jvec) = 0.0_JPRB
  call CHAVARINAD (YL_ZZVECS(jvec))
  IF (YL_ZZVECS(jvec)%linitcv) YL_ZZVECS(jvec)%initcv(:) = &
                       & YL_ZZVECS(jvec)%initcv(:) * YSCALPSQRT%data(:)
  IF (YL_ZZVECS(jvec)%nmoderr>0) YL_ZZVECS(jvec)%moderr(:) = 0.0_JPRB
  IF (YL_ZZVECS(jvec)%ltovscv  ) YL_ZZVECS(jvec)%tovscv(:) = 0.0_JPRB
  IF (YL_ZZVECS(jvec)%lam1d    ) YL_ZZVECS(jvec)%lamcv(:)  = 0.0_JPRB
  IF (YL_ZZVECS(jvec)%npara>0  ) YL_ZZVECS(jvec)%params(:) = 0.0_JPRB
enddo

WRITE (NULOUT,*) 'Eigenvalues are: ',zlam(1:JB_STRUCT%SKFCONF%NSKFVECS)

JB_STRUCT%JB_DATA%LSUBBG = .true.
JB_STRUCT%SKFCONF%LSKF   = .true.
JB_STRUCT%CONFIG%LSPFCE = LLSPFCE

!       6. Generate the Housholder transformations which rotate
!          coordinates so that JB_STRUCT%SKFDATA%YSKFROT is upper triangular. Save
!          this upper triangle in zU and replace JB_STRUCT%SKFDATA%YSKFROT with the
!          vectors which define the Householder transformations.

do jj=1,JB_STRUCT%SKFCONF%NSKFVECS
  CALL ALLGATHER_CVSECTION(JB_STRUCT%SKFDATA%YSKFROT(jj),zwork1(1:jj),1,jj)
  zps = DOT_PRODUCT(JB_STRUCT%SKFDATA%YSKFROT(jj),JB_STRUCT%SKFDATA%YSKFROT(jj)) &
   & - DOT_PRODUCT(zwork1(1:jj),zwork1(1:jj))  

  if (zwork1(jj) < 0.0_JPRB) then
    zU(jj,jj) = -sqrt(zps+zwork1(jj)*zwork1(jj))
  else
    zU(jj,jj) =  sqrt(zps+zwork1(jj)*zwork1(jj))
  endif

  zwork1(jj) = zwork1(jj) - zU(jj,jj)

  zps = zps + zwork1(jj)*zwork1(jj)

  CALL SET_CVSECTION(zwork1(jj:jj),JB_STRUCT%SKFDATA%YSKFROT(jj),jj,jj)

  zzps=sqrt(2.0_JPRB/zps)
  WHERE (jndx(:)>=jj) JB_STRUCT%SKFDATA%YSKFROT(jj)%data(:) = zzps * JB_STRUCT%SKFDATA%YSKFROT(jj)%data(:)

  zU(1:jj-1,jj) = zwork1(1:jj-1)

  do ji=jj+1,JB_STRUCT%SKFCONF%NSKFVECS
    zps = DOT_PRODUCT (JB_STRUCT%SKFDATA%YSKFROT(ji),JB_STRUCT%SKFDATA%YSKFROT(jj))
    if (jj > 1) then
      CALL ALLGATHER_CVSECTION(JB_STRUCT%SKFDATA%YSKFROT(ji),zwork2(1:jj-1),1,jj-1)
      zps = zps - DOT_PRODUCT (zwork1(1:jj-1),zwork2(1:jj-1))
    endif
    WHERE (jndx(:)>=jj) JB_STRUCT%SKFDATA%YSKFROT(ji)%data(:) = &
      & JB_STRUCT%SKFDATA%YSKFROT(ji)%data(:) - zps * JB_STRUCT%SKFDATA%YSKFROT(jj)%data(:)
  enddo
enddo

!          explicitly zero the low elements

do jj=2,JB_STRUCT%SKFCONF%NSKFVECS
  WHERE (jndx(:)<jj) JB_STRUCT%SKFDATA%YSKFROT(jj)%data(:) = 0.0_JPRB
enddo

!       7. Rotate the 'z' vectors

do jj=1,JB_STRUCT%SKFCONF%NSKFVECS
  do ji=1,JB_STRUCT%SKFCONF%NSKFVECS
    zps = DOT_PRODUCT (YL_ZZVECS(ji),JB_STRUCT%SKFDATA%YSKFROT(jj))
    YL_ZZVECS(ji)%data = YL_ZZVECS(ji)%data - zps*JB_STRUCT%SKFDATA%YSKFROT(jj)%data
  enddo
enddo

!       8. Solve for the elements of the inverse covariance matrix

do jj=1,JB_STRUCT%SKFCONF%NSKFVECS
  JB_STRUCT%SKFDATA%YSKFMAT(jj) = YL_ZZVECS(jj)
  do ji=1,jj-1
    JB_STRUCT%SKFDATA%YSKFMAT(jj)%data = JB_STRUCT%SKFDATA%YSKFMAT(jj)%data - JB_STRUCT%SKFDATA%YSKFMAT(ji)%data * zU(ji,jj)
  enddo
  JB_STRUCT%SKFDATA%YSKFMAT(jj)%data = JB_STRUCT%SKFDATA%YSKFMAT(jj)%data / zU(jj,jj)
enddo

!       9. Calculate Cholesky decomposition of E - alpha*transpose(F)*F
!          where alpha is chosen to ensure positive definiteness

WRITE (NULOUT,*) 'Inverse covariance matrix for the subspace:'
do jj=1,JB_STRUCT%SKFCONF%NSKFVECS
  CALL ALLGATHER_CVSECTION(JB_STRUCT%SKFDATA%YSKFMAT(jj),zU(:,jj),1,JB_STRUCT%SKFCONF%NSKFVECS)
  WRITE (NULOUT,*) 'column ',jj,':'
  WRITE (NULOUT,*) zU(:,jj)
enddo

do jj=1,JB_STRUCT%SKFCONF%NSKFVECS
  if (zU(jj,jj) <= 0.0_JPRB) then
    write (NULOUT,*) 'Error: non-positive diagonal element. Element ',jj,' is ',zU(jj,jj)
    call ABOR1 ('SUSKF: non-positive diagonal element')
  endif
enddo

do jj=1,JB_STRUCT%SKFCONF%NSKFVECS
  do ji=1,jj-1
    zU(ji,jj) = 0.5_JPRB*(zU(ji,jj) + zU(jj,ji))
    zU(jj,ji) = zU(ji,jj)
  enddo
enddo

itries=1
zalpha = 0.0_JPRB
DO jtry=1,itries+1

  do jj=1,JB_STRUCT%SKFCONF%NSKFVECS
    CALL SET_CVSECTION(zU(1:jj,jj),JB_STRUCT%SKFDATA%YSKFMAT(jj),1,jj)
    CALL ALLGATHER_CVSECTION(JB_STRUCT%SKFDATA%YSKFMAT(jj),zwork1(:),1,JB_STRUCT%SKFCONF%NSKFVECS)
    do ji=1,jj
      CALL ALLGATHER_CVSECTION(JB_STRUCT%SKFDATA%YSKFMAT(ji),zwork2,1,JB_STRUCT%SKFCONF%NSKFVECS)
      zwork1(ji) = zwork1(ji) - DOT_PRODUCT(JB_STRUCT%SKFDATA%YSKFMAT(jj),JB_STRUCT%SKFDATA%YSKFMAT(ji)) &
       & + DOT_PRODUCT(zwork1,zwork2)  
      CALL SET_CVSECTION(zwork1(ji:ji),JB_STRUCT%SKFDATA%YSKFMAT(jj),ji,ji)
    enddo
  enddo

  do jj=1,JB_STRUCT%SKFCONF%NSKFVECS
    CALL ALLGATHER_CVSECTION(JB_STRUCT%SKFDATA%YSKFMAT(jj),zmat(1:jj,jj),1,jj)
  enddo

  if (JPRB == N_DEFAULT_REAL_KIND) then
    call SPOTRF ('U',JB_STRUCT%SKFCONF%NSKFVECS,zmat,JB_STRUCT%SKFCONF%NSKFVECS,info)
  ELSEIF (JPRB == N_DOUBLE_KIND) then
    call DPOTRF ('U',JB_STRUCT%SKFCONF%NSKFVECS,zmat,JB_STRUCT%SKFCONF%NSKFVECS,info)
  else
    call ABOR1 ('REAL(KIND=JPRB) is neither default real nor double precision')
  endif

  do jj=1,JB_STRUCT%SKFCONF%NSKFVECS
    CALL SET_CVSECTION(zmat(1:jj,jj),JB_STRUCT%SKFDATA%YSKFMAT(jj),1,jj)
  enddo

  if (info == 0) then
    EXIT
  ELSEIF (info > 0 .and. jtry <= itries) then
    zalpha = zalpha*0.5_JPRB
    if (jtry == itries) zalpha=0.0_JPRB
    write (NULOUT,*) 'Warning: reducing x-correlations by ',zalpha
    do jj=1,JB_STRUCT%SKFCONF%NSKFVECS
      WHERE(jndx(:)>JB_STRUCT%SKFCONF%NSKFVECS) JB_STRUCT%SKFDATA%YSKFMAT(jj)%data(:) = &
                             &   zalpha * JB_STRUCT%SKFDATA%YSKFMAT(jj)%data(:)
    enddo
  else
    write (NULOUT,*) 'Error: Cholesky decomp. failed in suskf'
    call ABOR1 ('Cholesky decomposition failed in suskf')
  endif
ENDDO

!       9.5 Copy elements of JB_STRUCT%SKFDATA%YSKFMAT into JB_STRUCT%SKFDATA%SKFSUBMAT

do jj=1,JB_STRUCT%SKFCONF%NSKFVECS
  CALL ALLGATHER_CVSECTION(JB_STRUCT%SKFDATA%YSKFMAT(jj),JB_STRUCT%SKFDATA%SKFSUBMAT(:,jj),1,JB_STRUCT%SKFCONF%NSKFVECS)
enddo

!      10. Dealocate arrays

DO jvec=1,JB_STRUCT%SKFCONF%NSKFVECS
  CALL DEALLOCATE_CTLVEC(YL_ZZVECS(jvec))
ENDDO
DEALLOCATE (YL_ZZVECS)
DEALLOCATE (zU    )
DEALLOCATE (zmat  )
DEALLOCATE (zlam  )
DEALLOCATE (zwork1)
DEALLOCATE (zwork2)
DEALLOCATE(JNDX)

IF (LHOOK) CALL DR_HOOK('SUSKF',1,ZHOOK_HANDLE)

!-------------------------------------------------------------------------------

CONTAINS

  SUBROUTINE READ_NAMSKF (YLSKFCONF,KLUN)
    USE YOMJG    , ONLY : TYPE_SKF_CONFIG
    USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

    TYPE(TYPE_SKF_CONFIG), INTENT(INOUT) :: YLSKFCONF
    INTEGER(KIND=JPIM), INTENT(IN) :: KLUN

    REAL(KIND=JPRB) :: ZHOOK_HANDLE
    NAMELIST/NAMSKF/ YLSKFCONF

#include "posnam.intfb.h"

    IF (LHOOK) CALL DR_HOOK('SUSKF%READ_NAMSKF',0,ZHOOK_HANDLE)

    CALL POSNAM(KLUN,'NAMSKF')
    READ(KLUN,NAMSKF)

    IF (LHOOK) CALL DR_HOOK('SUSKF%READ_NAMSKF',1,ZHOOK_HANDLE)
  END SUBROUTINE READ_NAMSKF

!-------------------------------------------------------------------------------

  SUBROUTINE WRITE_NAMSKF (YLSKFCONF,KLUN)
    USE YOMJG    , ONLY : TYPE_SKF_CONFIG
    USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

    TYPE(TYPE_SKF_CONFIG), INTENT(INOUT) :: YLSKFCONF
    INTEGER(KIND=JPIM), INTENT(IN) :: KLUN

    REAL(KIND=JPRB) :: ZHOOK_HANDLE
    NAMELIST/NAMSKF/ YLSKFCONF

#include "posnam.intfb.h"

    IF (LHOOK) CALL DR_HOOK('SUSKF%WRITE_NAMSKF',0,ZHOOK_HANDLE)

    WRITE(KLUN,NAMSKF)

    IF (LHOOK) CALL DR_HOOK('SUSKF%WRITE_NAMSKF',1,ZHOOK_HANDLE)
  END SUBROUTINE WRITE_NAMSKF

!-------------------------------------------------------------------------------

end subroutine suskf
