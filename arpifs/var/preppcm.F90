SUBROUTINE PREPPCM(YDGEOMETRY,YDFIELDS,YDGMV5,YDMODEL,YDVARBC)

!-----------------------------------------------------------------------
!   PREPPCM - Calculates the preconditioner for 'congrad'

!   Interface.
!   ----------

!      Implicit input:  Vectors in CINCGL

!      Implicit output: Eigenvalues and eigenvectors of the
!                       preconditioner in CPCCGL
!   Externals.
!   ----------

!   Reference.
!   ----------
!       IFS Documentation Chapter 7 Section 5

!   Author.
!   -------
!    Mike Fisher  *ECMWF*   94-05-03

!   Modifications.
!   --------------
!    Y.Tremolet   02-08-06 : Use control_vectors.
!    K. Yessad    03-10-01 : bugfix for congrad (after M. Fisher)
!    M.Hamrud     01-10-03 : Remove Fortran 66 constructs
!    M.Hamrud      01-Oct-2003 CY28 Cleaning
!    M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!    D.Salmond     18-Apr-2007 Use multiple processors for I/O
!    T.Wilhelmsson 28-Aug-2009 Move multiprocessor I/O to GETMINI2
!    M.Fisher      15-Feb-2013 SCALP_STRUCT
!    T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!    K. Yessad (July 2014): Move some variables.
!    A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!    O. Marsden     Augst 2016 Removed use of SPA3

!-----------------------------------------------------------------------

USE TYPE_MODEL     , ONLY : MODEL
USE GEOMETRY_MOD   , ONLY : GEOMETRY
USE FIELDS_MOD     , ONLY : FIELDS
USE YOMGMV         , ONLY : TGMV
USE PARKIND1       , ONLY : JPIM, JPRB
USE YOMHOOK        , ONLY : LHOOK, DR_HOOK
USE YOMMP0         , ONLY : NPROC, NPRINTLEV
USE YOMCT0         , ONLY : LALLOPR
USE YOMCVA         , ONLY : SCALP_STRUCT
USE YOMVAR         , ONLY : CFNPCV, NPCVECS, LMPCGL, LEVECCNTL, LEVECGRIB, R_MAX_CNUM_PC  
USE YOMJG          , ONLY : JB_STRUCT
USE YOMLUN         , ONLY : NULOUT
USE YOMVCGL        , ONLY : YVCGLPC, RCGLPC, NVCGLPC
USE YOMMSC         , ONLY : N_DEFAULT_REAL_KIND, N_DOUBLE_KIND
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR, ALLOCATE_CTLVEC, DEALLOCATE_CTLVEC,&
 & DOT_PRODUCT, ASSIGNMENT(=)
USE CONTROL_VECTORS_COMM_MOD, ONLY : ALLGATHER_CVSECTION, SET_CVSECTION
USE YOMGETMINI, ONLY : MIOPROC, RZVAZX, NUM_IO_PROCS, NUM_PROCS_PER_IO_PROC
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)
USE VARBC_CLASS,ONLY: CLASS_VARBC
USE YOMSPJB, ONLY : BACKGROUND
USE YOMTRAJ, ONLY : TRAJEC

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)   ,INTENT(IN)    :: YDGEOMETRY
TYPE(FIELDS)     ,INTENT(INOUT) :: YDFIELDS
TYPE(TGMV)       ,INTENT(INOUT) :: YDGMV5
TYPE(MODEL)      ,INTENT(INOUT) :: YDMODEL
TYPE(CLASS_VARBC),INTENT(INOUT) :: YDVARBC

TYPE(CONTROL_VECTOR) :: YLCGLWK(NPCVECS)

INTEGER(KIND=JPIM) :: INDARR(NPCVECS)
REAL(KIND=JPRB) :: ZQ(NPCVECS),ZLAM(NPCVECS),ZU(NPCVECS,NPCVECS),&
 & ZUUT(NPCVECS,NPCVECS),ZWORK(3*NPCVECS),ZZZ(NPCVECS)  
CHARACTER (LEN = 16) ::  CLFILE

INTEGER(KIND=JPIM) :: I, INFO, IK, INPCV, J, JI, JJ, JK, JVEC, II
INTEGER(KIND=JPIM) :: JVEC_START, JVEC_END, ICOUNT

LOGICAL ::  LLP

REAL(KIND=JPRB) :: ZA, ZPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "abor1.intfb.h"
#include "cain.intfb.h"
#include "cainin.intfb.h"
#include "chavar.intfb.h"
#include "getmini.intfb.h"
#include "getmini2.intfb.h"
#include "readvec.intfb.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREPPCM',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDGMV=>YDFIELDS%YRGMV, &
 & YDGFL=>YDFIELDS%YRGFL,YDSPEC=>YDFIELDS%YRSPEC, YDDIMF=>YDMODEL%YRML_GCONF%YRDIMF)

ASSOCIATE(NFD2D=>YDDIMF%NFD2D)
!-----------------------------------------------------------------------

ZUUT=0.0_JPRB
ZLAM=0.0_JPRB
ZWORK=0.0_JPRB

LLP = NPRINTLEV >= 1.OR. LALLOPR

!--- assign work file

DO J=1,NPCVECS
  CALL ALLOCATE_CTLVEC(YLCGLWK(J))
ENDDO

YDSPEC%SP3D(:,:,:) = 0.0_JPRB  !! was SPA3
IF(YDMP%NPSP==1)YDSPEC%SP2D(  :,1:NFD2D) = 0.0_JPRB

!--- read vectors, apply change of variable and copy to work file

JB_STRUCT%JB_DATA%LSUBBG = .FALSE.

NUM_PROCS_PER_IO_PROC=MAX(1,NPROC/NPCVECS)
NUM_IO_PROCS=NPROC/NUM_PROCS_PER_IO_PROC

IF(NUM_IO_PROCS > 1 .AND. .NOT.LEVECGRIB)THEN
  ALLOCATE(MIOPROC(NPCVECS))
  JVEC_END=0

  DO ICOUNT=1,(NPCVECS-1)/NUM_IO_PROCS+1

    ALLOCATE(RZVAZX(1))
    JVEC_START=JVEC_END+1
    JVEC_END=MIN(NPCVECS,JVEC_START+NUM_IO_PROCS-1)

    CLFILE = CFNPCV
    CALL GETMINI2(YDGEOMETRY,YLCGLWK(JVEC_START:JVEC_END),CLFILE,JVEC_START,JVEC_END,JB_STRUCT)

    DO JVEC=JVEC_START,JVEC_END
      IF (.NOT.LEVECCNTL) THEN
        CALL CAIN(YDGEOMETRY,YDFIELDS,YDMODEL%YRML_GCONF,YLCGLWK(JVEC),YDVARBC)
        CALL CHAVAR(YDGEOMETRY,YDFIELDS,YDGMV5,YDMODEL,YLCGLWK(JVEC),BACKGROUND,TRAJEC(0),YDVARBC,JB_STRUCT)
      ENDIF

      CALL GSTATS(1235,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JK)
      DO JK=1,YLCGLWK(JVEC)%NSIZEL
        YLCGLWK(JVEC)%DATA(JK) = YLCGLWK(JVEC)%DATA(JK) * SCALP_STRUCT%YSCALPSQRT%DATA(JK)
      ENDDO
!$OMP END PARALLEL DO
      CALL GSTATS(1235,1)
    ENDDO

    DEALLOCATE(RZVAZX)

  ENDDO

  DEALLOCATE(MIOPROC)

ELSE

DO JVEC=1,NPCVECS
  CLFILE = CFNPCV
  WRITE(CLFILE(7:9),'(I3.3)') JVEC
  IF (LEVECGRIB) THEN
!-- NB: CAININ and CHAVAR have not been converted to use SPA3JB/SPA2JB
    CALL READVEC(YDGEOMETRY,CLFILE,LDJB=.FALSE.,YDSP3=YDFIELDS%YRSPEC)
    IF (LEVECCNTL) THEN
      CALL CAININ(YDGEOMETRY,YDFIELDS,YDMODEL%YRML_GCONF,YLCGLWK(JVEC),YDVARBC)
    ELSE
      CALL CHAVAR(YDGEOMETRY,YDFIELDS,YDGMV5,YDMODEL,YLCGLWK(JVEC),BACKGROUND,TRAJEC(0),YDVARBC,JB_STRUCT)
    ENDIF
  ELSE
    CALL GETMINI(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,YLCGLWK(JVEC),JB_STRUCT,CLFILE)
    IF (.NOT.LEVECCNTL) THEN
      CALL CAIN(YDGEOMETRY,YDFIELDS,YDMODEL%YRML_GCONF,YLCGLWK(JVEC),YDVARBC)
      CALL CHAVAR(YDGEOMETRY,YDFIELDS,YDGMV5,YDMODEL,YLCGLWK(JVEC),BACKGROUND,TRAJEC(0),YDVARBC,JB_STRUCT)
    ENDIF
  ENDIF

  CALL GSTATS(1235,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JK)
  DO JK=1,YLCGLWK(JVEC)%NSIZEL
    YLCGLWK(JVEC)%DATA(JK) = YLCGLWK(JVEC)%DATA(JK) * SCALP_STRUCT%YSCALPSQRT%DATA(JK)
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1235,1)
ENDDO

ENDIF

JB_STRUCT%JB_DATA%LSUBBG = .NOT.JB_STRUCT%CONFIG%LCTLFG

!--- Perform Householder transformations to reduce the matrix of vectors
!--- to upper triangular

DO JJ=1,NPCVECS
  CALL ALLGATHER_CVSECTION(YDGEOMETRY,YLCGLWK(JJ),ZQ(1:JJ),1,JJ)

  ZPS = DOT_PRODUCT(YLCGLWK(JJ),YLCGLWK(JJ)) - DOT_PRODUCT(ZQ(1:JJ),ZQ(1:JJ))

  IF (ZQ(JJ) < 0.0_JPRB) THEN
    ZU(JJ,JJ) = -SQRT(ZPS+ZQ(JJ)*ZQ(JJ))
  ELSE
    ZU(JJ,JJ) =  SQRT(ZPS+ZQ(JJ)*ZQ(JJ))
  ENDIF

  ZQ(JJ) = ZQ(JJ) - ZU(JJ,JJ)

  DO JK=1,JJ-1
    ZU(JK,JJ) = ZQ(JK)
  ENDDO

  ZPS = ZPS + ZQ(JJ)*ZQ(JJ)

  ZZZ(1:JJ-1)=0.0_JPRB
  ZZZ(JJ)=ZQ(JJ)
  CALL SET_CVSECTION(YDGEOMETRY,ZZZ(1:JJ),YLCGLWK(JJ),1,JJ)

  CALL GSTATS(1235,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JK)
  DO JK=1,YLCGLWK(JJ)%NSIZEL
    YLCGLWK(JJ)%DATA(JK) = YLCGLWK(JJ)%DATA(JK) * SQRT(2.0_JPRB/ZPS)
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1235,1)

!--- we now have the Householder vector in ylcglwk(jj), and the non-zero
!--- elements of the transformed vector in ZU. Now apply the Householder
!--- transformations to the remaining vectors.

  DO JI=JJ+1,NPCVECS
    ZPS = DOT_PRODUCT (YLCGLWK(JJ),YLCGLWK(JI))
    CALL GSTATS(1235,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JK)
    DO JK=1,YLCGLWK(JI)%NSIZEL
      YLCGLWK(JI)%DATA(JK) = YLCGLWK(JI)%DATA(JK) - ZPS*YLCGLWK(JJ)%DATA(JK)
    ENDDO
!$OMP END PARALLEL DO
    CALL GSTATS(1235,1)
  ENDDO
ENDDO

!--- Multiply the upper triangle by its transpose and find eigenvectors
!--- and eigenvalues

DO JJ=1,NPCVECS
  DO JI=JJ+1,NPCVECS
    ZU(JI,JJ) = 0.0_JPRB
  ENDDO
ENDDO

DO JJ=1,NPCVECS
  DO JI=JJ,NPCVECS
    ZUUT(JI,JJ) = 0.0_JPRB
    DO JK=JI,NPCVECS
      ZUUT(JI,JJ) = ZUUT(JI,JJ) + ZU(JI,JK)*ZU(JJ,JK)
    ENDDO
  ENDDO
ENDDO

CALL GSTATS(1959,0)
IF (JPRB == N_DEFAULT_REAL_KIND) THEN
  CALL SSYEV ('V','L',NPCVECS,ZUUT,NPCVECS,ZLAM,ZWORK,3*NPCVECS,INFO)
ELSEIF (JPRB == N_DOUBLE_KIND) THEN
  CALL DSYEV ('V','L',NPCVECS,ZUUT,NPCVECS,ZLAM,ZWORK,3*NPCVECS,INFO)
ELSE
  CALL ABOR1 ('REAL(KIND=JPRB) is neither default real nor double precision')
ENDIF
CALL GSTATS(1959,1)

IF (INFO /= 0) THEN
  WRITE (NULOUT,*) 'preppcm: SSYEV/DSYEV returned with info=',INFO
  CALL ABOR1 ('preppcm: SSYEV/DSYEV returned non-zero return code')
ENDIF

!--- convert to eigenvalues of the preconditioner

DO JK=1,NPCVECS
  ZLAM(JK) = 1.0_JPRB / (1.0_JPRB - ZLAM(JK))
ENDDO

WRITE (NULOUT,*) 'preppcm: eigenvalues found are: ',(ZLAM(JI),JI=1,NPCVECS)

!--- sort eigenvalues with eigenvalues larger than 1 after eigenvalues 
!--- smaller than 1 and with eigenvalues larger than 1 sorted in decreasing
!--- order

DO JI=1,NPCVECS
  INDARR(JI) = JI
ENDDO

!--- straight insertion sort courtesy of Numerical Recipies

DO JJ=2,NPCVECS
  ZA = ZLAM(JJ)
  IK = INDARR(JJ)
  DO JI=JJ-1,1,-1
    IF (ZLAM(JI)>1.0_JPRB .AND. (ZLAM(JI)>=ZA .OR. ZA<=1.0_JPRB)) THEN
      II=JI
      EXIT
    ELSE
      II=0
    ENDIF
    ZLAM(JI+1) = ZLAM(JI)
    INDARR(JI+1) = INDARR(JI)
  ENDDO
  ZLAM(II+1) = ZA
  INDARR(II+1) = IK
ENDDO

INPCV = NPCVECS

DO WHILE (ZLAM(INPCV) <= 0.0_JPRB) 
  WRITE (NULOUT,*) 'Warning - eigenvalue less than 1: ',ZLAM(INPCV)
  INPCV = INPCV-1
  IF (INPCV == 0) THEN
    WRITE (NULOUT,*) 'preppcm: cannot form preconditioner - '//&
     & 'no positive eigenvalues.'  
    WRITE (NULOUT,*)'preppcm: minimisation will not be preconditioned.'
    EXIT
  ENDIF
ENDDO

IF (INPCV>0) THEN
  WRITE (NULOUT,*)'Number of preconditioning vectors selected is ',INPCV
  WRITE (NULOUT,*) 'preppcm: selected eigenvalues are: ',(ZLAM(JI),JI=1,INPCV)

!--- Save eigenvalues

  ALLOCATE (YVCGLPC(INPCV))
  DO I=1,INPCV
    CALL ALLOCATE_CTLVEC(YVCGLPC(I))
  ENDDO

  ALLOCATE (RCGLPC(INPCV))
  IF (LLP) WRITE(NULOUT,9) 'RCGLPC   ',SIZE(RCGLPC   ),SHAPE(RCGLPC   )

  NVCGLPC = INPCV
  RCGLPC(:) = MIN(R_MAX_CNUM_PC,ZLAM(1:INPCV))

!--- apply Householder transformations to the eigenvectors to get the
!--- eigenvectors of the preconditioner

  DO JJ=1,INPCV
    YVCGLPC(JJ) = 0.0_JPRB
    CALL SET_CVSECTION(YDGEOMETRY,ZUUT(1:NPCVECS,INDARR(JJ)),YVCGLPC(JJ),1,NPCVECS)

    DO JI=NPCVECS,1,-1
      ZPS = DOT_PRODUCT (YLCGLWK(JI),YVCGLPC(JJ))
      CALL GSTATS(1235,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JK)
      DO JK=1,YVCGLPC(JJ)%NSIZEL
        YVCGLPC(JJ)%DATA(JK) = YVCGLPC(JJ)%DATA(JK) - ZPS*YLCGLWK(JI)%DATA(JK)
      ENDDO
!$OMP END PARALLEL DO 
      CALL GSTATS(1235,1)
    ENDDO
  ENDDO

  DO J=1,NPCVECS
    CALL DEALLOCATE_CTLVEC(YLCGLWK(J))
  ENDDO
ELSE
  LMPCGL = .FALSE.
ENDIF

NPCVECS = INPCV

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!-----------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('PREPPCM',1,ZHOOK_HANDLE)
END SUBROUTINE PREPPCM
