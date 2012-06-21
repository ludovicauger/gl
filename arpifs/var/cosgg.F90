SUBROUTINE COSGG

!**** *COSGG*  - COST FUNCTION IN GRID POINT

!     Purpose.
!     --------
!     EVALUATE THE COST-FUNCTION AND THE GRADIENT

!**   Interface.
!     ----------
!        *CALL* *COSGG*

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        ? ? ?

!     Externals.
!     ----------
!        REESPE : Transform from grid point to spectral space

!     Reference.
!     ----------
!        ! ! !

!     Author.
!     -------
!        Laurent LABBE *CNRM/GMAP*

!     Modifications.
!     --------------
!        Original : 93-06-02
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of ZGPGR layout
!        Modified : 96-04-04 L.Isaksen   Adapted for Message Passing
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLEVL   ,NF3D     ,&
            &NFD2D    ,NSMAX    ,NSPEC2   ,NUMP
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NPROC
USE YOMCOSJR , ONLY : FALTSEL  ,FSURSEL  ,FSPALT   ,FSPSUR
USE YOMGEM   , ONLY : NSTAGP   ,NBDYSZ
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPSP     ,SP5SP
USE YOMLEG   , ONLY : RW
USE YOMLAP   , ONLY : NASM0    ,MYMS
USE YOMSENS  , ONLY : RPLON    ,RPLAT
USE YOMMP    , ONLY : MYLEVS   ,NPSP
USE MPL_MODULE


IMPLICIT NONE

!      -----------------------------------------------------------
CHARACTER*16 CLSPT0,CLAR1*5
REAL_B :: ZFSPALT(NFLEVL,NF3D,NUMP), ZFSPSUR(NFD2D,NUMP)
REAL_B :: ZSPGR(1,NSPEC2)
REAL_B :: ZGPGR(NBDYSZ)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IM, INM, IPLAT, IPLON, JIR, JLEV, JMLOC, JN, JVAR

!     LOCAL REAL SCALARS
REAL_B :: Z, ZDLAT, ZDLON, ZILAT, ZMET, ZPLAT, ZPLON, ZZF


!     ZFSPALT(.,.,.) : CONTRIBUTION TO THE COST FUNCTION FROM COSGG 
!     ZFSPSUR(.,.)     FOR ALT AND SUR

!      --------------------------------------------------------------

!*       1. Starts COSGG.
!           -------------

WRITE(NULOUT,'('' COSTRA ====       '')')

ZFSPALT(:,:,:)=FSPALT(:,:,:)
IF (NPSP == 1) ZFSPSUR(:,:)=FSPSUR(:,:)

!      --------------------------------------------------------------

!*       2. Finds the nearest grid point
!           ----------------------------

ZDLON=360._JPRB/NDLON
IF(RPLON <= 0) RPLON=RPLON+360._JPRB
IPLON=1+NINT(RPLON/ZDLON)
IF(IPLON >= NDLON) IPLON=1

ZDLAT=-180._JPRB*4._JPRB/(4._JPRB*REAL(NDGL,JPRB)+_TWO_)
ZILAT=90._JPRB-180._JPRB*3._JPRB/(4._JPRB*REAL(NDGL,JPRB)+_TWO_)
IPLAT=1+NINT((RPLAT-ZILAT)/ZDLAT)

ZPLON=ZDLON*(IPLON-1)
ZPLAT=ZILAT+ZDLAT*(IPLAT-1)
!     ----------------------------------------------------------------

!*      3. Computation of the gradient: DJ = R
!          -----------------------------------

ZGPGR(:) = _ZERO_
ZGPGR(IPLON+NSTAGP(IPLAT))=NDLON/RW(IPLAT)

CALL REESPE(1,1,ZSPGR,ZGPGR)
!     ----------------------------------------------------------------

!*    4. Computation of J = < R , X > on the sphere

DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  ZMET=_ONE_+REAL(MIN(1,IM),JPRB)
  DO JIR=0,MIN(1,IM)
    DO JN=IM,NSMAX
      INM=NASM0(IM)+(JN-IM)*2+JIR
      IF (NPSP == 1) THEN
        Z=ZMET*ZSPGR(1,INM)*SP5SP(INM)
        SPSP(INM)=SPSP(INM)+FSURSEL(1)*ZSPGR(1,INM)
        FSPSUR(1,JMLOC) = FSPSUR(1,JMLOC) + Z
      ENDIF
      DO JLEV=1,NFLEVL
        Z=_ZERO_
        SPVOR(JLEV,INM)=SPVOR(JLEV,INM)
        FSPALT(JLEV,1,JMLOC)=FSPALT(JLEV,1,JMLOC)+Z
        Z=_ZERO_
        SPDIV(JLEV,INM)=SPDIV(JLEV,INM)
        FSPALT(JLEV,2,JMLOC)=FSPALT(JLEV,2,JMLOC)+Z
      ENDDO
    ENDDO
  ENDDO
ENDDO

!*       5. Writes diagnostics.
!           -------------------

ZZF=_ZERO_
DO JMLOC=1,NUMP
  DO JVAR=1,NF3D
    DO JLEV=1,NFLEVL
      ZZF=ZZF+(FSPALT(JLEV,JVAR,JMLOC)-ZFSPALT(JLEV,JVAR,JMLOC))*&
       &FALTSEL(MYLEVS(JLEV),JVAR)
    ENDDO
  ENDDO
ENDDO
IF (NPSP == 1) THEN
  DO JMLOC=1,NUMP
    DO JVAR=1,NFD2D
      ZZF=ZZF+(FSPSUR(JVAR,JMLOC)-ZFSPSUR(JVAR,JMLOC))*FSURSEL(JVAR)
    ENDDO
  ENDDO
ENDIF
IF (NPROC > 1) THEN
  CALL MPL_ALLREDUCE(ZZF,'SUM',LDREPROD=.FALSE.)
ENDIF

WRITE(NULOUT,FMT='('' ** COSGG ** '')')
WRITE(NULOUT,FMT='('' => Chosen point Lon:'',E13.7)') RPLON
WRITE(NULOUT,FMT='(''                 Lat:'',E13.7)') RPLAT
WRITE(NULOUT,FMT='('' => Nearest grid-point Lon:'',E13.7)')ZPLON
WRITE(NULOUT,FMT='('' =>                    Lat:'',E13.7)')ZPLAT
WRITE(UNIT=NULOUT,FMT='(1X,'' COST FUNCTION = '',E13.7)') ZZF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE COSGG
