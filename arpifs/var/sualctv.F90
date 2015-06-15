SUBROUTINE SUALCTV (YDCVA_STRUCT, YDCVA_DATA)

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
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMCT0   , ONLY : LCANARI, LALLOPR, LELAM
USE YOMDIMO  , ONLY : NOBTOVG, NOBTOVBP, NOBNTV, NOBNTVG, NOBNTVBP
USE YOMLUN   , ONLY : NULOUT
USE YOMCVA   , ONLY : CVA_DATA_TYPE
USE YOMJG    , ONLY : JB_STRUCT
USE YOMVAR   , ONLY : LTOVSCV, LINITCV, LCLDSINK, LTSCV, LREPRO4DVAR
USE YOMSATS  , ONLY : TOVSCVBG, TOVSCVER, TOVSCVX, TOVSCVX5, &
 & NVATOVOFF, NVATOVLENP, NVATOVLEN, NVATOVLENG
USE YOMANCS  , ONLY : RMDI
USE YOMMP0   , ONLY : NPROC, NPRTRW, MYPROC, MYSETW, MY_REGION_NS, MY_REGION_EW, &
 & N_REGIONS, N_REGIONS_NS, N_REGIONS_EW, NPRINTLEV
USE YOMMP    , ONLY : YRMP
USE YOMGEM   , ONLY : YRGEM
USE YOMMODERR, ONLY : NSERR, NDIM_MODERR, NVE3D, NVE2D, NGRBMERRCTL
USE YOMTS    , ONLY : TSCVX, TSCVX5, NVATSOFF, TSCVBG, TSCVER
USE CONTROL_VECTORS_DATA_MIX, ONLY : SETUP_CTLVEC, CONTROL_VECTOR_DATA_STRUCT

!      -----------------------------------------------------------------

IMPLICIT NONE

TYPE(CONTROL_VECTOR_DATA_STRUCT), POINTER :: YDCVA_STRUCT
TYPE(CVA_DATA_TYPE), POINTER :: YDCVA_DATA

!      -----------------------------------------------------------------

LOGICAL :: LLP
INTEGER(KIND=JPIM) :: J,JSCALE,INSP1,IVATSOFF
INTEGER(KIND=JPIM), ALLOCATABLE :: IGPTOTL(:,:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUALCTV',0,ZHOOK_HANDLE)
ASSOCIATE(NMSMAX=>YRDIM%NMSMAX, NPROMA=>YRDIM%NPROMA, NSMAX=>YRDIM%NSMAX, &
 & NFLEVG=>YRDIMV%NFLEVG, NFLEVL=>YRDIMV%NFLEVL, &
 & NGPTOTL=>YRGEM%NGPTOTL, &
 & MYLEVS=>YRMP%MYLEVS)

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
    ALLOCATE(TOVSCVBG(NVATOVLEN,YDCVA_DATA%NVATOVV))
    ALLOCATE(TOVSCVER(NVATOVLEN,YDCVA_DATA%NVATOVV))
    ALLOCATE(TOVSCVX(NVATOVLEN,YDCVA_DATA%NVATOVV))
    ALLOCATE(TOVSCVX5(NVATOVLEN,YDCVA_DATA%NVATOVV))
    ALLOCATE(NVATOVOFF(NPROC))
    ALLOCATE(NVATOVLENP(NPROC))

    NVATOVOFF(1)=0
    DO J=2,NPROC
      NVATOVOFF(J)=NVATOVOFF(J-1)+NOBTOVBP(J-1)
    ENDDO
    NVATOVLENP(:)=NOBTOVBP(:)
    TOVSCVBG(:,:)=RMDI
    TOVSCVER(:,:)=RMDI

    IF(LLP)WRITE(NULOUT,999) 'TOVSCVBG',SIZE(TOVSCVBG),SHAPE(TOVSCVBG)
    IF(LLP)WRITE(NULOUT,999) 'TOVSCVER',SIZE(TOVSCVER),SHAPE(TOVSCVER)
    IF(LLP)WRITE(NULOUT,999) 'TOVSCVX ',SIZE(TOVSCVX) ,SHAPE(TOVSCVX)
    IF(LLP)WRITE(NULOUT,999) 'TOVSCVX5',SIZE(TOVSCVX5),SHAPE(TOVSCVX5)
    IF(LLP)WRITE(NULOUT,999) 'NVATOVOFF',SIZE(NVATOVOFF),SHAPE(NVATOVOFF)
  ENDIF

! -----------------------------------------------------------

! TS Control variable

  IF (LTSCV) THEN
    CALL FLUSH(NULOUT)
    ALLOCATE(TSCVBG(NOBNTVG))
    ALLOCATE(TSCVX(NOBNTVG))
    ALLOCATE(TSCVX5(NOBNTVG))
    ALLOCATE(NVATSOFF(NPROC))
    IF(LLP)WRITE(NULOUT,999) 'TSCVX',SIZE(TSCVX) ,SHAPE(TSCVX)
    IF(LLP)WRITE(NULOUT,999) 'TSCVX5',SIZE(TSCVX5) ,SHAPE(TSCVX5)
    IF(LLP)WRITE(NULOUT,999) 'NVATSOFF',SIZE(NVATSOFF),SHAPE(NVATSOFF)
    NVATSOFF(1)=0
    DO J=2,NPROC
      NVATSOFF(J)=NVATSOFF(J-1)+NOBNTVBP(J-1)
    ENDDO
    TSCVBG(:)=RMDI
    TSCVER=RMDI
  ENDIF

!  Setup defaults for control vector type

  IF (LTSCV) THEN
   IVATSOFF=NVATSOFF(MYPROC)
  ELSE
   IVATSOFF=0
  ENDIF

  
  IF (JB_STRUCT%WJBCONF%LJBWAVELET) THEN
    IF (LELAM) THEN
! in LAM wavelets, we don't actually use JB_STRUCT%GRID_DEFINITION
! but we use it to pass some data to setup_ctlvec
      INSP1=2
      ALLOCATE (IGPTOTL(INSP1,N_REGIONS_NS,N_REGIONS_EW))
      IGPTOTL(1,:,:) = NGPTOTL(:,:)
      IGPTOTL(2,:,:) = NGPTOTL(:,:)
      ALLOCATE (JB_STRUCT%GRID_DEFINITION(INSP1))
      JB_STRUCT%GRID_DEFINITION(:)%NBLOCKSL= &
       &  (/ JB_STRUCT%LAMWAVELET_INFO%NWAVLATS,JB_STRUCT%LAMWAVELET_INFO%NWAVDIMY /)
      JB_STRUCT%GRID_DEFINITION(:)%NBLOCKSG= &
       &  (/ JB_STRUCT%LAMWAVELET_INFO%NWAVDIMX,JB_STRUCT%LAMWAVELET_INFO%NWAVDIMY /)
      JB_STRUCT%GRID_DEFINITION(:)%NGPTOTG =(/ 1,2 /)
    ELSE
      INSP1 = JB_STRUCT%WJBCONF%N_WAVELET_SCALES+1
      ALLOCATE (IGPTOTL(JB_STRUCT%WJBCONF%N_WAVELET_SCALES+1,N_REGIONS_NS,N_REGIONS_EW))

      DO JSCALE=1,JB_STRUCT%WJBCONF%N_WAVELET_SCALES+1
        IGPTOTL(JSCALE,:,:) = JB_STRUCT%GRID_DEFINITION(JSCALE)%NGPTOTL(:,:)
      ENDDO
    ENDIF
  ELSE
    INSP1 = 1
    ALLOCATE (IGPTOTL(1,N_REGIONS_NS,N_REGIONS_EW))
    IGPTOTL(1,:,:) = NGPTOTL(:,:)

!   Allocate JB_STRUCT%GRID_DEFINITION anyhow, because some compilers don't like dummy
!   arguments which are entities without any adress - Ryad El Khatib.
    ALLOCATE (JB_STRUCT%GRID_DEFINITION(INSP1))
  ENDIF

  CALL SETUP_CTLVEC(YDCVA_STRUCT,YDCVA_DATA%NVA3D,YDCVA_DATA%NVA2D,YDCVA_DATA%NVA1D,&
   & YDCVA_DATA%NGRBVAR,LINITCV,NSMAX,NMSMAX, &
   & NDIM_MODERR,NVE3D,NVE2D,NSERR,NGRBMERRCTL,YDCVA_DATA%NVAPARAM,LELAM,&
   & JB_STRUCT%WJBCONF%LJBWAVELET,LTOVSCV,NVATOVLEN,NVATOVLENG,&
   & NVATOVLENP,YDCVA_DATA%NVATOVV,NVATOVOFF, &
   & NPROMA,NFLEVL,NFLEVG,MYLEVS, INSP1, &
   & JB_STRUCT%GRID_DEFINITION(:)%NBLOCKSL,JB_STRUCT%GRID_DEFINITION(:)%NBLOCKSG, &
   & IGPTOTL,JB_STRUCT%GRID_DEFINITION%NGPTOTG, &
   & N_REGIONS,N_REGIONS_NS,N_REGIONS_EW,&
   & MY_REGION_NS,MY_REGION_EW,NPROC,MYPROC, &
   & NOBNTV,NOBNTVG,LTSCV,IVATSOFF,LREPRO4DVAR,MYSETW,NPRTRW)

  DEALLOCATE (IGPTOTL)

  IF (LELAM .OR. .NOT.JB_STRUCT%WJBCONF%LJBWAVELET) THEN
    DEALLOCATE(JB_STRUCT%GRID_DEFINITION)
  ENDIF

!      -----------------------------------------------------------

!*       4.    PRINTS.
!              -------

  WRITE(UNIT=NULOUT,FMT='('' DEFINITION OF THE CONTROL VARIABLE'')')
  IF (LELAM) THEN
    WRITE(UNIT=NULOUT,FMT='('' LAM 1D, ydcva_data%NVA1D= '',I3)') ydcva_data%NVA1D
  ENDIF
  WRITE(UNIT=NULOUT,FMT='('' LTOVSCV='',L2,'' ydcva_data%NVATOVV='',I6,'' ydcva_data%NVATOV='',I6)')&
   & LTOVSCV,ydcva_data%NVATOVV,ydcva_data%NVATOV  

ENDIF NOT_CANARI

!      -----------------------------------------------------------------
999 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUALCTV',1,ZHOOK_HANDLE)
END SUBROUTINE SUALCTV
