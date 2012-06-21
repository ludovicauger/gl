SUBROUTINE SUALCTV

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
!        D. VASILJEVIC AND J. PAILLEUX  *ECMWF*

!     Modifications.
!     --------------
!        Original  90-06-20
!     D.Vasiljevic 90-11-20
!     P.Gauthier   91-01-25 : Allocation for Kalman filter
!     W.Heckley    91-02-20
!     W.Heckley    91-10-10
!     F.Bouttier   92-09-29 : Kalman cleanup
!     L.Labbe      93-04-13 : Orography as control variable
!     R.EL Khatib  93-04-02 : Set-up defaults controled by LECMWF
!     L.Isaksen    95-06-06 : Reordering of spectral arrays
!     F.Bouttier   96-01-15 : Remove VATRA from variational jobs
!     L.Isaksen    96-02-20 : Message Passing option added
!     E.Andersson  96-08-01 : Precalculated SQRT(SCALP)
!     M.Hamrud     97-10-12 : Changed NVA3D to not depend on level
!     M.Siroka     97-11-02 : Folloving PLM - mods for LELAM
!     M.Hamrud     98-01-10 : VAZX etc. distributed vectors
!     E.Andersson  98-07-03 : TOVS control variable
!     M.Siroka     98-12-09 : mean wind is not a control variable in LELAM 131
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFTHER   ,NFD2D    ,NSMAX    ,&
            &NS3D     ,NS2D     ,NSEFRE
USE YOMCT0   , ONLY : NCONF    ,NPRINTLEV,LCANARI  ,LALLOPR  ,LELAM    ,NPROC
USE YOMDIMO  , ONLY : NOBTOVG  ,NOBTOV   ,NOBTOVBP
USE YOMCT0B  , ONLY : LECMWF
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMCVA   , ONLY : NVATRU   ,NVAFIE   ,NVAFRE   ,NVADIM   ,&
            &NOBPAC   ,NVA3D    ,NVA2D    ,VAZX     ,VAZG     ,&
            &RCOVK    ,VKAH     ,VKAR     ,VKAZ     ,VKWEI    ,&
            &SCALP    ,SCALPSQRT,WORK_CVS ,VBZX     ,VBZG     ,&
            &SCALP_DV ,SCALPSQRT_DV       ,&
            &NVATOV   ,NVATOVV
USE YOMWAVELET, ONLY : LJBWAVELET, N_WAVELET_CUTOFFS,N_WAVELET_SCALES
USE YOMVAR   , ONLY : LTOVSCV
USE YOMTVRAD , ONLY : TOVSCVBG ,TOVSCVER ,TOVSCVX  ,TOVSCVX5 ,&
            &NVATOVINDX,NVATOVOFF
USE YOMANCS  , ONLY : RMDI
USE YOM_DISTRIBUTED_VECTORS
USE YEMCVA   , ONLY : NVA1D


IMPLICIT NONE

LOGICAL LLP
INTEGER_M :: IU,IV,IVAFIE,JFIE,JVAR,J,JLEV,JV,JL,JSCALE,INPM1,INPP1,IFRE
#include "namcva.h"
!      -----------------------------------------------------------------

!*       1.    Allocate space.
!              ---------------

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT
IF (LLP) WRITE(NULOUT,'('' SUALCTV PRINTOUTS '')')
ALLOCATE(NVA3D(NS3D))
IF(LLP)WRITE(IU,9) 'NVA3D    ',SIZE(NVA3D    ),SHAPE(NVA3D    )
ALLOCATE(NVA2D(NS2D))
IF(LLP)WRITE(IU,9) 'NVA2D    ',SIZE(NVA2D    ),SHAPE(NVA2D    )
IF (LELAM) THEN
  ALLOCATE(NVA1D(2,NFLEVG))
  WRITE(NULOUT,9) 'NVA1D    ',SIZE(NVA1D    ),SHAPE(NVA1D    )
ENDIF
!     ------------------------------------------------------------------

!*       2.    Set default values.
!              -------------------


!        2.1 Set implicit default values

NVATRU  = NSMAX
NOBPAC  = 1
NVATOVV=1

!        2.3   READ NAMELIST.
CALL POSNAM(NULNAM,'NAMCVA')
READ(NULNAM,NAMCVA)
IF(NVATRU > NSMAX) NVATRU = NSMAX

IF(NCONF/100 == 0.OR.NCONF/100 == 2.OR.NCONF/100 == 9)THEN
  IV=0
ELSE
  IV=1
ENDIF
!       Vorticity, divergence + thermodynamic variables
DO JFIE=1,2+NFTHER
  NVA3D(JFIE)=IV
ENDDO
!       Any passive fields will not be part of the control varaiable
DO JFIE=2+NFTHER+1,NS3D
  NVA3D(JFIE)=0
ENDDO
DO JFIE=1,NS2D
  NVA2D(JFIE)=IV
ENDDO
IF (LELAM) THEN
  IF (NCONF  /=  131) THEN
    DO JFIE=1,2
      DO JLEV=1,NFLEVG
        NVA1D(JFIE,JLEV)=IV
      ENDDO
    ENDDO
  ELSE
    DO JFIE=1,2
      DO JLEV=1,NFLEVG
        NVA1D(JFIE,JLEV)=0
      ENDDO
    ENDDO
  ENDIF
ENDIF
IF(NCONF == 121.OR.NCONF == 122.OR.NCONF == 123.OR.&
   &NCONF == 321.OR.NCONF == 322.OR.NCONF == 323.OR.&
   &NCONF == 421.OR.NCONF == 422.OR.NCONF == 423.OR.&
   &NCONF == 521.OR.NCONF == 522.OR.NCONF == 523.OR.&
   &NCONF == 621.OR.NCONF == 622.OR.NCONF == 623.OR.&
   &NCONF == 821)THEN
  DO JFIE=NFD2D+1,NS2D
    NVA2D(JFIE)=0
  ENDDO
ENDIF
IF(NCONF == 122.OR.NCONF == 322.OR.NCONF == 422 &
               &.OR.NCONF == 522.OR.NCONF == 622)THEN
  NVA3D(2)=0
  NVA2D(1)=0
ENDIF
IF(NCONF == 123.OR.NCONF == 323.OR.NCONF == 423 &
               &.OR.NCONF == 523.OR.NCONF == 623)THEN
  NVA3D(1)=0
ENDIF
IF(NCONF == 101.OR.NCONF == 301.OR.NCONF == 401 &
               &.OR.NCONF == 501.OR.NCONF == 601 &
               &.OR.NCONF == 131.OR.NCONF == 151 &
               &.OR.NCONF == 801.OR.NCONF == 351) THEN
  DO JFIE=NFD2D+1,NS2D
    NVA2D(JFIE)=0
  ENDDO
ENDIF

NVAFIE=0
DO JFIE=1,NS3D
  NVAFIE=NVAFIE+NVA3D(JFIE)*NFLEVG
ENDDO
DO JFIE=1,NS2D
  NVAFIE=NVAFIE+NVA2D(JFIE)
ENDDO

IF (.NOT.LELAM) THEN
  NVAFRE=(NVATRU+1)*(NVATRU+1)
!DP
  IF (LCANARI) THEN
    NVADIM=MAX(NVAFIE*NVAFRE,0)
  ELSE
    NVADIM=MAX(NVAFIE*NVAFRE,1)
  ENDIF
!DP
ELSE
  IVAFIE=0
  DO JV=1,2
    DO JL=1,NFLEVG
      IVAFIE=IVAFIE+NVA1D(JV,JL)
    ENDDO
  ENDDO

  NVAFRE=NSEFRE
  NVADIM=NVAFIE*NVAFRE+IVAFIE
ENDIF

IF (LJBWAVELET) THEN
  NVADIM=0
  DO JSCALE=1,N_WAVELET_SCALES+1
    IF (JSCALE == 1) THEN
      INPM1=NSMAX
    ELSE
      INPM1=N_WAVELET_CUTOFFS(JSCALE-1)
    ENDIF
    IF (JSCALE >= N_WAVELET_SCALES) THEN
      INPP1=-1
    ELSE
      INPP1=N_WAVELET_CUTOFFS(JSCALE+1)
    ENDIF

    IFRE = (INPM1+1)*(INPM1+1) - (INPP1+1)*(INPP1+1)

    NVADIM = NVADIM + IFRE*NVAFIE
  ENDDO

  NVADIM=MAX(NVADIM,1)
ENDIF

!     TOVS control variable.
IF(.NOT.LTOVSCV) NVATOVV=0
NVATOV=NVATOVV*NOBTOVG
NVADIM=NVADIM+NVATOV
!      -----------------------------------------------------------

!*       3.    Allocate space.
!              ---------------

CALL ALLOCATE_VECTOR(VAZX,NVADIM)
IF(LLP)WRITE(IU,9) 'VAZX     ',SIZE(VAZX%local     ),SHAPE(VAZX%local     )

CALL ALLOCATE_VECTOR(VAZG,NVADIM)
IF(LLP)WRITE(IU,9) 'VAZG     ',SIZE(VAZG%local     ),SHAPE(VAZG%local     )

CALL ALLOCATE_VECTOR(SCALP_DV,NVADIM)
IF(LLP)WRITE(IU,9) 'SCALP_DV  ',&
 &SIZE(SCALP_DV%local    ),SHAPE(SCALP_DV%local    )

CALL ALLOCATE_VECTOR(SCALPSQRT_DV,NVADIM)
IF(LLP)WRITE(IU,9) 'SCALPSQRT_DV',&
 &SIZE(SCALPSQRT_DV%local),SHAPE(SCALPSQRT_DV%local)

ALLOCATE(SCALP(NVADIM))
IF(LLP)WRITE(IU,9) 'SCALP     ',SIZE(SCALP),SHAPE(SCALP)

ALLOCATE(SCALPSQRT(NVADIM))
IF(LLP)WRITE(IU,9) 'SCALPSQRT',SIZE(SCALPSQRT),SHAPE(SCALPSQRT)

CALL ALLOCATE_VECTOR(WORK_CVS,NVADIM)
IF(LLP)WRITE(IU,9) 'WORK_CVS',SIZE(WORK_CVS%local),SHAPE(WORK_CVS%local)

IF(NCONF/100 == 3.AND.NCONF /= 351)THEN
  ALLOCATE(VBZX(NVAFIE*NVAFRE))
  IF(LLP)WRITE(IU,9) 'VBZX     ',SIZE(VBZX     ),SHAPE(VBZX     )

  ALLOCATE(VBZG(NVAFIE*NVAFRE))
  IF(LLP)WRITE(IU,9) 'VBZG     ',SIZE(VBZG     ),SHAPE(VBZG     )

  ALLOCATE(RCOVK(NVAFIE*NVAFRE,NVAFIE*NVAFRE))
  IF(LLP)WRITE(IU,9) 'RCOVK    ',SIZE(RCOVK    ),SHAPE(RCOVK    )

  ALLOCATE(VKWEI(NVAFIE*NVAFRE,NOBPAC))
  IF(LLP)WRITE(IU,9) 'VKWEI    ',SIZE(VKWEI    ),SHAPE(VKWEI    )

  ALLOCATE(VKAH(NOBPAC,NVAFIE*NVAFRE))
  IF(LLP)WRITE(IU,9) 'VKAH     ',SIZE(VKAH     ),SHAPE(VKAH     )

  ALLOCATE(VKAR(NOBPAC,NOBPAC))
  IF(LLP)WRITE(IU,9) 'VKAR     ',SIZE(VKAR     ),SHAPE(VKAR     )

  ALLOCATE(VKAZ(NOBPAC))
  IF(LLP)WRITE(IU,9) 'VKAZ     ',SIZE(VKAZ     ),SHAPE(VKAZ     )
ENDIF
IF(LTOVSCV) THEN
  ALLOCATE(TOVSCVBG(NOBTOV,NVATOVV))
  ALLOCATE(TOVSCVER(NOBTOV,NVATOVV))
  ALLOCATE(TOVSCVX(NOBTOV,NVATOVV))
  ALLOCATE(TOVSCVX5(NOBTOV,NVATOVV))
  ALLOCATE(NVATOVINDX(NOBTOVG))
  ALLOCATE(NVATOVOFF(NPROC))
!       Dummy values need to be set, because there may be some calls to
!       cain and chavar etc. BEFORE the real numbers are set (in mkglobstab)
  DO J=1,NOBTOVG
    NVATOVINDX(J)=J
  ENDDO
  NVATOVOFF(1)=0
  DO J=2,NPROC
    NVATOVOFF(J)=NVATOVOFF(J-1)+NOBTOVBP(J-1)
  ENDDO
  TOVSCVBG(:,:)=RMDI
  TOVSCVER(:,:)=RMDI
  IF(LLP)WRITE(IU,9) 'TOVSCVBG',SIZE(TOVSCVBG),SHAPE(TOVSCVBG)
  IF(LLP)WRITE(IU,9) 'TOVSCVER',SIZE(TOVSCVER),SHAPE(TOVSCVER)
  IF(LLP)WRITE(IU,9) 'TOVSCVX ',SIZE(TOVSCVX) ,SHAPE(TOVSCVX)
  IF(LLP)WRITE(IU,9) 'TOVSCVX5',SIZE(TOVSCVX5),SHAPE(TOVSCVX5)
  IF(LLP)WRITE(IU,9) 'NVATOVINDX',SIZE(NVATOVINDX),SHAPE(NVATOVINDX)
  IF(LLP)WRITE(IU,9) 'NVATOVOFF',SIZE(NVATOVOFF),SHAPE(NVATOVOFF)
ENDIF
!      -----------------------------------------------------------------

!*       4.    PRINTS.
!              -------

WRITE(UNIT=NULOUT,FMT='('' DEFINITION OF THE CONTROL VARIABLE'')')
IF (NPRINTLEV >= 1) THEN
  DO JVAR=1,NS3D
    WRITE(UNIT=NULOUT,FMT='('' 3D, JVAR= '',I3,4X,I3)')JVAR,NVA3D(JVAR)
  ENDDO
  DO JVAR=1,NS2D
    WRITE(UNIT=NULOUT,FMT='('' 2D, JVAR= '',I3,4X,I3)')JVAR,NVA2D(JVAR)
  ENDDO
  IF (LELAM) THEN
    DO JVAR=1,2
      WRITE(UNIT=NULOUT,FMT='('' 1D, JVAR= '',I3,2X,35I3)')&
       &JVAR,(NVA1D(JVAR,JLEV),JLEV=1,NFLEVG)
    ENDDO
  ENDIF
ENDIF
WRITE(UNIT=NULOUT,FMT='('' NVATRU = '',I6,'' NVAFIE = '',I6 &
                       &,'' NVAFRE = '',I6,'' NVADIM = '',I9 &
                       &,'' NOBPAC = '',I6,'' LTOVSCV= '',L2 &
                       &,'' NVATOVV= '',I6,'' NVATOV = '',I6)')&
 &NVATRU,NVAFIE,NVAFRE,NVADIM,NOBPAC,LTOVSCV,NVATOVV,NVATOV

!      -----------------------------------------------------------------
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

RETURN
END SUBROUTINE SUALCTV


