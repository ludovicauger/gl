SUBROUTINE SUALCTV(YDGEOMETRY,YDCVA_STRUCT, YDCVA_DATA, YD_JB_STRUCT)

!**** *SUALCTV* - ROUTINE TO ALLOCATE SPACE FOR CONTROL VARIABLE
!                 AND INITIALISE IT.

!     Purpose.
!     --------
!           Initialize what is the control variable and allocate
!        space for arrays depending on the size of the control variable.

!**   Interface.
!     ----------
!        *CALL* *SUALCTV

!        Explicit arguments : None
!        --------------------
!          ydcva_struct - structure of type CVA_STRUCT_TYPE (typically CVA_STRUCT)
!          ydcva_data   - structure of type CVA_DATA_TYPE (typically CVA_DATA)

!        Implicit arguments :
!        --------------------
!        COMMON YOMCVA

!     Method.
!     -------
!        See documentation

!     Externals.    ALLOCA of the Memory Manager
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      D. VASILJEVIC AND J. PAILLEUX  *ECMWF*  90-06-20

!     Modifications.
!     --------------
!     F.Taillefer  02-11-01 : return if CANARI
!     Y.Tremolet   02-08-14 : Use control_vectors.
!     C. Fischer   03-04-01 : Update Setup_ctlvec for aladin
!     M.Hamrud     01-Oct-2003 CY28 Cleaning
!     M.Hamrud     01-Dec-2003 CY28R1 Cleaning
!     M.Fisher     17-Mar-2004 Wavelet Jb
!     Y.Tremolet   27-Jul-2004 Control vector changes
!     L.Auger      01-Nov-2004 Ts control vector slice
!     C. Fischer   21-May-2005 nva1d=2 in Aladin 3dvar (the tiny start of a huge revolution)
!     A. Deckmyn   01-Oct-2008 LAM-wavelet-Jb
!     T. Montmerle 24-May-2011 Oopsization
!     M.Fisher     15-Feb-2013 Structures 
!     T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     K. Yessad (July 2014): Move some variables.
!     Y. Michel, MF, June 2018 Extention of the control variable for sqrt EnVar
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LCANARI, LALLOPR, LELAM
USE YOMDIMO  , ONLY : NOBTOVG, NOBTOVBP, NOBNTV, NOBNTVG, NOBNTVBP
USE YOMLUN   , ONLY : NULOUT
USE YOMCVA   , ONLY : CVA_DATA_TYPE
USE YOMJG    , ONLY : TYPE_JB_STRUCT
<<<<<<< HEAD
USE YOMVAR   , ONLY : LTOVSCV, LINITCV, LCLDSINK, LTSCV, LREPRO4DVAR, &
 &  LCVALPHA
USE YOMSATS  , ONLY : TOVSCVBG, TOVSCVER, TOVSCVX, TOVSCVX5,&
 & NVATOVOFF, NVATOVLENP, NVATOVLEN, NVATOVLENG
=======
USE YOMVAR   , ONLY : LTOVSCV, LINITCV, LCLDSINK, LREPRO4DVAR, LENSCV
USE YOMSATS  , ONLY : NVATOVOFF, NVATOVLENP, NVATOVLEN, NVATOVLENG
>>>>>>> mf-CY46T1_bf.02
USE YOMANCS  , ONLY : RMDI
USE YOMMP0   , ONLY : NPROC, NPRTRW, MYPROC, MYSETW, MY_REGION_NS, MY_REGION_EW,&
 & N_REGIONS, N_REGIONS_NS, N_REGIONS_EW, NPRINTLEV
USE YOMMODERR, ONLY : NSERR, NDIM_MODERR, NVE3D, NVE2D, NGRBMERRCTL
<<<<<<< HEAD
USE YOMALPHA , ONLY : NGRBALPCV
USE YOMTS    , ONLY : TSCVX, TSCVX5, NVATSOFF, TSCVBG, TSCVER
=======
>>>>>>> mf-CY46T1_bf.02
USE CONTROL_VECTORS_DATA_MIX, ONLY : SETUP_CTLVEC, CONTROL_VECTOR_DATA_STRUCT
USE YOMENSCOV, ONLY : NENS
!      -----------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY),INTENT(IN)    :: YDGEOMETRY
TYPE(CONTROL_VECTOR_DATA_STRUCT), POINTER, INTENT(IN) :: YDCVA_STRUCT
TYPE(CVA_DATA_TYPE), POINTER, INTENT(INOUT) :: YDCVA_DATA
TYPE(TYPE_JB_STRUCT), INTENT(INOUT) :: YD_JB_STRUCT

!      -----------------------------------------------------------------

LOGICAL :: LLP
INTEGER(KIND=JPIM) :: J,JSCALE,INSP1
INTEGER(KIND=JPIM), ALLOCATABLE :: IGPTOTL(:,:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
#ifdef __INTEL_COMPILER
INTRINSIC :: SHAPE ! Fails with Intel compiler as it thinks we use ATLAS shape function
#endif


!      -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUALCTV',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, &
  & YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDLAP=>YDGEOMETRY%YRLAP)
ASSOCIATE(NMSMAX=>YDDIM%NMSMAX, NPROMA=>YDDIM%NPROMA, NSMAX=>YDDIM%NSMAX, &
 & NUMP=>YDDIM%NUMP, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLEVL=>YDDIMV%NFLEVL, &
 & NGPTOTL=>YDGEM%NGPTOTL, &
 & MYLEVS=>YDMP%MYLEVS, MYMS=>YDLAP%MYMS, &
 & NALLMS=>YDMP%NALLMS, NPSURF=>YDMP%NPSURF, NPTRLL=>YDMP%NPTRLL, &
 & NPTRMS=>YDMP%NPTRMS, NUMLL=>YDMP%NUMLL)

!      -----------------------------------------------------------------

LLP = NPRINTLEV >= 1.OR. LALLOPR
IF (LLP) WRITE(NULOUT,'('' SUALCTV PRINTOUTS '')')

!     ------------------------------------------------------------------

!*       2.    Set default values.
!              -------------------

!        2.1 Set implicit default values

!     TOVS control variable.
IF(LTOVSCV) THEN
  YDCVA_DATA%NVATOVV=1
  IF(LCLDSINK) YDCVA_DATA%NVATOVV=3
  NVATOVLEN=NOBTOVBP(MYPROC)
  NVATOVLENG=NOBTOVG
ELSE
  YDCVA_DATA%NVATOVV=0
  NVATOVLEN=0
  NVATOVLENG=0
ENDIF

YDCVA_DATA%NVATOV=YDCVA_DATA%NVATOVV*NVATOVLENG

NOT_CANARI : IF (.NOT. LCANARI) THEN

  IF(LTOVSCV) THEN
    IF(.NOT.ALLOCATED(NVATOVOFF)) ALLOCATE(NVATOVOFF(NPROC))
    IF(.NOT.ALLOCATED(NVATOVLENP)) ALLOCATE(NVATOVLENP(NPROC))

    NVATOVOFF(1)=0
    DO J=2,NPROC
      NVATOVOFF(J)=NVATOVOFF(J-1)+NOBTOVBP(J-1)
    ENDDO
    NVATOVLENP(:)=NOBTOVBP(:)

    IF(LLP)WRITE(NULOUT,999) 'NVATOVOFF',SIZE(NVATOVOFF),SHAPE(NVATOVOFF)
  ENDIF

! -----------------------------------------------------------


  IF (YD_JB_STRUCT%WJBCONF%LJBWAVELET) THEN
    IF (LELAM) THEN
! in LAM wavelets, we don't actually use YD_JB_STRUCT%GRID_DEFINITION
! but we use it to pass some data to setup_ctlvec
      INSP1=2
      ALLOCATE (IGPTOTL(INSP1,N_REGIONS_NS,N_REGIONS_EW))
      IGPTOTL(1,:,:) = NGPTOTL(:,:)
      IGPTOTL(2,:,:) = NGPTOTL(:,:)
      ALLOCATE (YD_JB_STRUCT%GRID_DEFINITION(INSP1))
      YD_JB_STRUCT%GRID_DEFINITION(:)%NBLOCKSL= &
       &  (/ YD_JB_STRUCT%LAMWAVELET_INFO%NWAVLATS,YD_JB_STRUCT%LAMWAVELET_INFO%NWAVDIMY /)
      YD_JB_STRUCT%GRID_DEFINITION(:)%NBLOCKSG= &
       &  (/ YD_JB_STRUCT%LAMWAVELET_INFO%NWAVDIMX,YD_JB_STRUCT%LAMWAVELET_INFO%NWAVDIMY /)
      YD_JB_STRUCT%GRID_DEFINITION(:)%NGPTOTG =(/ 1,2 /)
    ELSE
      INSP1 = YD_JB_STRUCT%WJBCONF%N_WAVELET_SCALES+1
      ALLOCATE (IGPTOTL(YD_JB_STRUCT%WJBCONF%N_WAVELET_SCALES+1,N_REGIONS_NS,N_REGIONS_EW))

      DO JSCALE=1,YD_JB_STRUCT%WJBCONF%N_WAVELET_SCALES+1
        IGPTOTL(JSCALE,:,:) = YD_JB_STRUCT%GRID_DEFINITION(JSCALE)%NGPTOTL(:,:)
      ENDDO
    ENDIF
  ELSE
    INSP1 = 1
    ALLOCATE (IGPTOTL(1,N_REGIONS_NS,N_REGIONS_EW))
    IGPTOTL(1,:,:) = NGPTOTL(:,:)

!   Allocate YD_JB_STRUCT%GRID_DEFINITION anyhow, because some compilers don't like dummy
!   arguments which are entities without any adress - Ryad El Khatib.
    ALLOCATE (YD_JB_STRUCT%GRID_DEFINITION(INSP1))
  ENDIF

  CALL SETUP_CTLVEC(YDCVA_STRUCT,YDCVA_DATA%NVA3D,YDCVA_DATA%NVA2D,YDCVA_DATA%NVA1D,&
   & YDCVA_DATA%NGRBVAR,LINITCV,LENSCV,NSMAX,NMSMAX,NENS, &
   & NDIM_MODERR,NVE3D,NVE2D,NSERR,NGRBMERRCTL,YDCVA_DATA%NVAPARAM,LELAM,&
   & LCVALPHA, YDCVA_DATA%NALPHA,YDCVA_DATA%NCA2D,NGRBALPCV,&
   & YD_JB_STRUCT%WJBCONF%LJBWAVELET,LTOVSCV,NVATOVLEN,NVATOVLENG,&
   & NVATOVLENP,YDCVA_DATA%NVATOVV,NVATOVOFF, &
   & NPROMA,NFLEVL,NFLEVG,MYLEVS,NUMP,MYMS,NALLMS,NPTRMS,NUMLL,NPTRLL,NPSURF,INSP1, &
   & YD_JB_STRUCT%GRID_DEFINITION(:)%NBLOCKSL,YD_JB_STRUCT%GRID_DEFINITION(:)%NBLOCKSG, &
   & IGPTOTL,YD_JB_STRUCT%GRID_DEFINITION%NGPTOTG, &
   & N_REGIONS,N_REGIONS_NS,N_REGIONS_EW,&
   & MY_REGION_NS,MY_REGION_EW,NPROC,MYPROC, &
<<<<<<< HEAD
   & NOBNTV,NOBNTVG,LTSCV,IVATSOFF,LREPRO4DVAR,MYSETW,NPRTRW)
=======
   & NOBNTV,NOBNTVG,LREPRO4DVAR,MYSETW,NPRTRW)

>>>>>>> mf-CY46T1_bf.02
  DEALLOCATE (IGPTOTL)

  IF (LELAM .OR. .NOT.YD_JB_STRUCT%WJBCONF%LJBWAVELET) THEN
    DEALLOCATE(YD_JB_STRUCT%GRID_DEFINITION)
  ENDIF

!      -----------------------------------------------------------

!*       4.    PRINTS.
!              -------

  WRITE(UNIT=NULOUT,FMT='('' DEFINITION OF THE CONTROL VARIABLE'')')
  IF (LELAM) THEN
    WRITE(UNIT=NULOUT,FMT='('' LAM 1D, ydcva_data%NVA1D= '',I3)') YDCVA_DATA%NVA1D
  ENDIF
  WRITE(UNIT=NULOUT,FMT='('' LTOVSCV='',L2,'' ydcva_data%NVATOVV='',I6,'' ydcva_data%NVATOV='',I6)')&
   & LTOVSCV,YDCVA_DATA%NVATOVV,YDCVA_DATA%NVATOV  

ENDIF NOT_CANARI

!      -----------------------------------------------------------------
999 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUALCTV',1,ZHOOK_HANDLE)
END SUBROUTINE SUALCTV
