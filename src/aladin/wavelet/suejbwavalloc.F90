SUBROUTINE SUEJBWAVALLOC

! Purpose :
! ---------
!   Allocation and initialisation of Aladin wavelet-Jb variables

! Interface :
! -----------

! Externals :
! -----------
!   POSNAM

! Method :
! --------

! Reference :
! -----------
!   Alex Deckmyn & Loik Berre : complex wavelets for B.E.C.

! Author :
! --------
!   29-Sep-2008 Alex Deckmyn    RMIB

! Modifications:
! --------------

! End Modifications
!------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULOUT
USE YEMWAVELET,ONLY : NWAVITER  ,NWAVSCALES,NGPX      ,NGPY      , &
                    &  NWAVDIMX  ,NWAVDIMY  ,NWAVBLOCKS,NBLOCKXY  , &
                    &  SCALESIZEX,SCALESIZEY,  &
                    &  NMINLEV   ,NMAXLEV   ,NWAVMINX  ,NWAVMAXX  , &
                    &  NWAVXDIST ,NLEVDIST  ,NFLEVW    ,NWAVLATS  , &
                    &  WAV_CV_VER     ,WAV_CV_HOR,&
                    &  WAV_B_EIGVAL   ,WAV_B_EIGVEC      ,WAV_B_SIGMAB , &
                    &  WAV_B_EIGVAL_3D, WAV_B_EIGVAL_3Dsp, &
                    &  WAV_B_EIGVEC_3D, WAV_B_EIGVEC_3Dsp, &
                    &  WAV_B_SIGMAB_3D, WAV_B_SIGMAB_2D, &
                    &  WAV_CV_VER_3D  , WAV_CV_VER_3Dsp, &
                    &  WAV_CV_HOR_3D  , WAV_CV_HOR_2D, &
                    &  LWAV_SP, NWAV_SP
USE YOMDIM    ,ONLY : NFLEVG 
USE YOMCT0    ,ONLY : NPROC
USE YOMMP    , ONLY : MYPROC

!------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: JJ,JL,ICPULEFT,IPERCPU
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEJBWAVALLOC',0,ZHOOK_HANDLE)
!------------------------------------------------------------------

WRITE (NULOUT,*) 'SUEJBWAVALLOC: STARTING ALLOCATION'

! Initialisations of various variables
NWAVDIMX = NGPX/2**(NWAVITER-NWAVSCALES)
NWAVDIMY = NGPY/2**(NWAVITER-NWAVSCALES)
NWAVBLOCKS = 3*NWAVSCALES + 1
WRITE(NULOUT,*) 'NWAVITER=',NWAVITER,'NWAVSCALES=',NWAVSCALES, &
         &  'NWAVDIMX=',NWAVDIMX,'NWAVDIMY=',NWAVDIMY

ALLOCATE(SCALESIZEX(NWAVBLOCKS))
ALLOCATE(SCALESIZEY(NWAVBLOCKS))

SCALESIZEX(1:4)=NGPX/2**NWAVITER
SCALESIZEY(1:4)=NGPY/2**NWAVITER
DO JJ=2,NWAVSCALES
  SCALESIZEX((3*JJ-1):(3*JJ+1))=2*SCALESIZEX((3*JJ-4):(3*JJ-2))
  SCALESIZEY((3*JJ-1):(3*JJ+1))=2*SCALESIZEY((3*JJ-4):(3*JJ-2))
ENDDO
WRITE(NULOUT,*) 'SCALESIZEX=',SCALESIZEX

ALLOCATE(NBLOCKXY(NWAVDIMX,NWAVDIMY))
NBLOCKXY(1:SCALESIZEX(1),1:SCALESIZEY(1))=1_JPIM

DO JJ=2,NWAVBLOCKS-2,3
  NBLOCKXY((SCALESIZEX(JJ)+1):(2*SCALESIZEX(JJ)),1:SCALESIZEY(JJ) ) = JJ
  NBLOCKXY(1:SCALESIZEX(JJ),(SCALESIZEY(JJ)+1):(2*SCALESIZEY(JJ)) )  = JJ + 1
  NBLOCKXY((SCALESIZEX(JJ)+1):(2*SCALESIZEX(JJ)), &
         & (SCALESIZEY(JJ)+1):(2*SCALESIZEY(JJ)) )  = JJ + 2
ENDDO

! Currently, this default is hard coded:
NWAV_SP = NPROC
IF (MYPROC==NWAV_SP) THEN
  LWAV_SP=.TRUE.
ENDIF

WRITE(NULOUT,*) 'MYPROC=',MYPROC,'LWAV_SP=', LWAV_SP

! Allocate control vector structure
! (distributed over PE's !)
ALLOCATE(NLEVDIST(NPROC,2))
ALLOCATE(NWAVXDIST(NPROC,2))

IPERCPU=(NFLEVG/NPROC) 
ICPULEFT=MODULO(NFLEVG,NPROC)

NLEVDIST(1,1) = 1
IF (ICPULEFT > 0) THEN
  NLEVDIST(1,2) = IPERCPU + 1
  ICPULEFT = ICPULEFT -1
ELSE
  NLEVDIST(1,2) = IPERCPU
ENDIF
  
DO JL=2,NPROC
  NLEVDIST(JL,1) = NLEVDIST(JL-1,2) + 1
  IF (ICPULEFT > 0) THEN
    NLEVDIST(JL,2) = NLEVDIST(JL,1) + IPERCPU
    ICPULEFT = ICPULEFT -1
  ELSE
    NLEVDIST(JL,2) = NLEVDIST(JL,1) + IPERCPU - 1
  ENDIF
ENDDO
 
NMINLEV = NLEVDIST(MYPROC,1)
NMAXLEV = NLEVDIST(MYPROC,2)
NFLEVW= NMAXLEV-NMINLEV+1
WRITE(NULOUT,*) 'NLEVDIST(:,1):',NLEVDIST(:,1)
WRITE(NULOUT,*) 'NLEVDIST(:,2):',NLEVDIST(:,2)

! The wavelet-style control vector structures
ALLOCATE(WAV_CV_HOR_3D(NWAVDIMX,NWAVDIMY,NFLEVW,1:4,4))
WAV_CV_HOR_3D(:,:,:,:,:) = 0.0_JPRB
WAV_CV_HOR%vor => WAV_CV_HOR_3D(:,:,:,:,1)
WAV_CV_HOR%div => WAV_CV_HOR_3D(:,:,:,:,2)
WAV_CV_HOR%tmp => WAV_CV_HOR_3D(:,:,:,:,3)
WAV_CV_HOR%hum => WAV_CV_HOR_3D(:,:,:,:,4)
IF (LWAV_SP) THEN
  ALLOCATE(WAV_CV_HOR_2D(NWAVDIMX,NWAVDIMY,1:4,1))
  WAV_CV_HOR_2D(:,:,:,:) = 0.0_JPRB
  WAV_CV_HOR%sp => WAV_CV_HOR_2D(:,:,:,1)
ENDIF
WRITE (NULOUT,*) 'WAV_CV_HOR_3D allocated. Dimensions:', SHAPE(WAV_CV_HOR%vor )
IPERCPU=(NWAVDIMX/NPROC)
ICPULEFT=MODULO(NWAVDIMX,NPROC)

NWAVXDIST(1,1) = 1
IF (ICPULEFT > 0) THEN
  NWAVXDIST(1,2) = IPERCPU + 1
  ICPULEFT = ICPULEFT -1
ELSE
  NWAVXDIST(1,2) = IPERCPU
ENDIF
  
DO JL=2,NPROC
  NWAVXDIST(JL,1) = NWAVXDIST(JL-1,2) + 1
  IF (ICPULEFT > 0) THEN
    NWAVXDIST(JL,2) = NWAVXDIST(JL,1) + IPERCPU 
    ICPULEFT = ICPULEFT -1
  ELSE
    NWAVXDIST(JL,2) = NWAVXDIST(JL,1) + IPERCPU - 1
  ENDIF
ENDDO

NWAVMINX = NWAVXDIST(MYPROC,1)
NWAVMAXX = NWAVXDIST(MYPROC,2)
NWAVLATS = NWAVMAXX - NWAVMINX + 1
WRITE(NULOUT,*) 'NWAVXDIST(:,1):',NWAVXDIST(:,1)
WRITE(NULOUT,*) 'NWAVXDIST(:,2):',NWAVXDIST(:,2)

ALLOCATE(WAV_CV_VER_3D(NFLEVG,NWAVLATS,NWAVDIMY,1:4,3))
WAV_CV_VER_3D(:,:,:,:,:) = 0.0_JPRB
ALLOCATE(WAV_CV_VER_3Dsp(NFLEVG+1,NWAVLATS,NWAVDIMY,1:4,1))
WAV_CV_VER_3Dsp(:,:,:,:,:) = 0.0_JPRB

WAV_CV_VER%vor => WAV_CV_VER_3D(:,:,:,:,1)
WAV_CV_VER%div => WAV_CV_VER_3D(:,:,:,:,2)
WAV_CV_VER%hum => WAV_CV_VER_3D(:,:,:,:,3)
WAV_CV_VER%tmpsp => WAV_CV_VER_3Dsp(:,:,:,:,1)
! --------------------------------------------------------------------

! allocate Jb structures
! ----------------------
! the eigenmatrices are in every PE:
! They are in fact complex-valued, so we need to add a dimension
! or just let the orientation-index vary from 1:4 .
ALLOCATE(WAV_B_EIGVEC_3D(NFLEVG,NFLEVG,NWAVBLOCKS,4,3))
ALLOCATE(WAV_B_EIGVEC_3Dsp(NFLEVG+1,NFLEVG+1,NWAVBLOCKS,4,1))
WAV_B_EIGVEC_3D = 0.0_JPRB
WAV_B_EIGVEC_3Dsp = 0.0_JPRB

WAV_B_EIGVEC%vor => WAV_B_EIGVEC_3D(:,:,:,:,1)
WAV_B_EIGVEC%div => WAV_B_EIGVEC_3D(:,:,:,:,2)
WAV_B_EIGVEC%hum => WAV_B_EIGVEC_3D(:,:,:,:,3)
WAV_B_EIGVEC%tmpsp => WAV_B_EIGVEC_3Dsp(:,:,:,:,1)
WRITE(NULOUT,*) 'Allocated WAV_B_EIGVEC: ',SHAPE(WAV_B_EIGVEC_3D)

! The eigenvalues should be stratified according to "X"
ALLOCATE(WAV_B_EIGVAL_3D(NFLEVG,NWAVLATS,NWAVDIMY,2,3))
ALLOCATE(WAV_B_EIGVAL_3Dsp(NFLEVG+1,NWAVLATS,NWAVDIMY,2,1))
WAV_B_EIGVAL_3D = 0.0_JPRB
WAV_B_EIGVAL_3Dsp = 0.0_JPRB

WAV_B_EIGVAL%vor => WAV_B_EIGVAL_3D(:,:,:,:,1)
WAV_B_EIGVAL%div => WAV_B_EIGVAL_3D(:,:,:,:,2)
WAV_B_EIGVAL%hum => WAV_B_EIGVAL_3D(:,:,:,:,3)
WAV_B_EIGVAL%tmpsp => WAV_B_EIGVAL_3Dsp(:,:,:,:,1)
WRITE(NULOUT,*) 'Allocated WAV_B_EIGVAL: ',SHAPE(WAV_B_EIGVAL_3D)


! The (horizontal) sigma-b
! These can be distributed without much problem
ALLOCATE(WAV_B_SIGMAB_3D(NWAVDIMX,NWAVDIMY,NFLEVW,2,4))
WAV_B_SIGMAB_3D = 0.0_JPRB

WAV_B_SIGMAB%vor => WAV_B_SIGMAB_3D(:,:,:,:,1)
WAV_B_SIGMAB%div => WAV_B_SIGMAB_3D(:,:,:,:,2)
WAV_B_SIGMAB%tmp => WAV_B_SIGMAB_3D(:,:,:,:,3)
WAV_B_SIGMAB%hum => WAV_B_SIGMAB_3D(:,:,:,:,4)
IF (LWAV_SP) THEN
  ALLOCATE(WAV_B_SIGMAB_2D(NWAVDIMX,NWAVDIMY,2,1))
  WAV_B_SIGMAB_2D = 0.0_JPRB
  WAV_B_SIGMAB%sp => WAV_B_SIGMAB_2D(:,:,:,1)
ENDIF
WRITE(NULOUT,*) 'Allocated WAV_B_SIGMAB: ',SHAPE(WAV_B_SIGMAB_3D)

!------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEJBWAVALLOC',1,ZHOOK_HANDLE)
END SUBROUTINE SUEJBWAVALLOC
