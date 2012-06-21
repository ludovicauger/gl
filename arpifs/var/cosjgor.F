      SUBROUTINE COSJGOR

!**** *COSJGOR* - GUESS COST FUNCTION FOR OROGRAPHY

!     Purpose.
!     --------
!     EVALUATE THE GUESS COST-FUNCTION AND ITS GRADIENT

!**   Interface.
!     ----------
!        *CALL* *COSJGOR*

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
!        REESPESM : Transform from grid point to spectral space
!        SPEREESM : Transform from spectral to grid point space

!     Reference.
!     ----------
!        ! ! !

!     Author.
!     -------
!        Laurent LABBE *CNRM/GMAP*

!     Modifications.
!     --------------
!        Original : 93-11-10
!        Modified : 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        M. Hamrud  :  95-10-01 - Interface block for SUSPEC
!        Modified : 95-12-22 M.Hamrud    Change of ZREEL layout
!        M. Hamrud  :  95-10-30 - Removed CLCONF
!        L.Isaksen  :  96-04-04 - Adapted for Message Passing
!     R. El Khatib  :  98-04-02 - Arg. LLFIRST for SUSPEC always .TRUE. in Arp/Ifs
!        E.Holm     :  97-11-28 - Call to SUSPEC changed (incl. ozone)
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLSM    ,NFLEV    ,NF3D     ,
     &            NFD2D    ,NFC2D    ,NSMAX    ,NSPEC2   ,NUMP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMLAP   , ONLY : NASM0    ,MYMS
      USE YOMCT0   , ONLY : LMESSP
      USE YOMCOSJB , ONLY : FJBCOST  ,RINCLJB
      USE YOMCOSJC , ONLY : FJCCOST
      USE YOMGEM   , ONLY : NSTAGP   ,NBDYSZ
      USE YOMSP    , ONLY : SP7VOR   ,SP7DIV   ,SP7T     ,SP7Q     ,
     &            SP7O3    ,SP7W     ,SP7S     ,SP7SPD   ,SP7SVD   ,
     &            SP7SV    ,SP7SP    ,SPOR     ,SP5OR    ,SP7OR
      USE YOMSENS  , ONLY : SIGOR    ,ESIGOR   ,SCALOR
      USE YOMMP    , ONLY : MYSETB   ,NSTA     ,NONL     ,NPTRFLOFF
      USE YOMCVA   , ONLY : NVATOVV

      IMPLICIT LOGICAL(L)
!      -----------------------------------------------------------
      CHARACTER*16 CLSPT0,CLAR1*5
      REAL ZFJBCOSTG(NF3D+NFD2D+NFC2D+NVATOVV,0:NSMAX)
      REAL ZFJCCOSTG(NF3D+NFD2D+NFC2D+NVATOVV,0:NSMAX)
      REAL ZSPORO(1,NSPEC2)
      REAL ZSPGR(1,NSPEC2)
      REAL ZSPJG(1,NSPEC2)
      REAL ZSPDIF(1,NSPEC2)
      REAL ZGPORO(NBDYSZ)
      REAL ZGPGR(NBDYSZ)
      REAL ZGPJG(NBDYSZ)
      REAL ZGPDIF(NBDYSZ)

      INTERFACE
#include "suspec.h"
#include "gathercost1.h"
      END INTERFACE

      REAL :: ZSP7UB(1:NFLEV), ZSP7VB(1:NFLEV)

!      --------------------------------------------------------------

!*      1. Starts COSJGOR.
!          ---------------
      WRITE(NULOUT,'('' COSJGOR ====     '')')

      IREP=0
!      --------------------------------------------------------------

!*      2. Computes the departures in spectral space
!          -----------------------------------------

!*      2.1 Reads the reference orography -> SP7

      LLINOR=.FALSE.
      LLFIRST=.TRUE.
        CALL SUSPEC(LLFIRST,2,SP7VOR,SP7DIV,SP7T,SP7Q,SP7O3,SP7W,
     &              SP7S,SP7SPD,SP7SVD,SP7SV,SP7SP,SP7OR,ZSP7UB,
     &              ZSP7VB,LLINOR,LLSPOR)

!*      2.2 Reads the current orography -> SP5


      CALL STEPO('B00000000')

!*      2.3 Computes the departures SP5-SP7

      ZSPDIF(1,:)=SP5OR(:)-SP7OR(:)
      ZSPORO(1,:)=SP7OR(:)
!     ----------------------------------------------------------------

!*      3. Transforms in grid point space
!          ------------------------------

      CALL SPEREESM(1,1,ZSPDIF,ZGPDIF,.FALSE.)
      CALL SPEREESM(1,1,ZSPORO,ZGPORO,.FALSE.)
!     ----------------------------------------------------------------

!*      4. Computes Jg and its gradient in GG space
!          ----------------------------------------

      DO JGL=1,NDGL
        IF (LMESSP) THEN
          IST=NSTA(NPTRFLOFF+JGL,MYSETB)
          IEND=NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1
        ELSE
          IST=0
          IEND=NDLSM
        ENDIF
        DO JLON=IST,IEND
          ZSIG=MAX(ESIGOR,ABS(SIGOR*ZGPORO(JLON+NSTAGP(JGL))))
          ZGPJG(JLON+NSTAGP(JGL))=   ZGPDIF(JLON+NSTAGP(JGL))/ ZSIG
          ZGPGR(JLON+NSTAGP(JGL))=2.*ZGPDIF(JLON+NSTAGP(JGL))/(ZSIG**2)
        ENDDO
      ENDDO

!     ----------------------------------------------------------------

!*      5. Transforms in spectral space
!          ----------------------------

      CALL REESPESM(1,1,ZSPJG,ZGPJG)
      CALL REESPESM(1,1,ZSPGR,ZGPGR)

!     ----------------------------------------------------------------

!*      6. Computes the cost function and the norm of the gradient
!          -------------------------------------------------------

!*      6.1 Cost function

      FJBCOST(:,:)=0.

      RINCLJB(:)=0.
      RINCLJB(NF3D+NFD2D+1:NF3D+NFD2D+NFC2D)=1.

      IVAR=NFD2D+1
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        ZMET=1.+REAL(MIN(1,IM))
        DO JIR=0,MIN(1,IM)
          DO JN=IM,NSMAX
            INM=NASM0(IM)+(IM-JN)*2+JIR
            FJBCOST(NF3D+IVAR,JMLOC)=FJBCOST(NF3D+IVAR,JMLOC)+
     &                     ZSPJG(1,INM)*ZMET*SCALOR*ZSPJG(1,INM)
          ENDDO
        ENDDO
      ENDDO

!*      6.2 Norm of the gradient

      ZGRNORM=0.
      DO JMLOC=1,NUMP 
        IM=MYMS(JMLOC)
        ZMET=1.+REAL(MIN(1,IM))
        DO JIR=0,MIN(1,IM)
          DO JN=IM,NSMAX
            INM=NASM0(IM)+(IM-JN)*2+JIR
            ZGRNORM=ZGRNORM+ZMET*ZSPGR(1,INM)**2
          ENDDO
        ENDDO
      ENDDO
      ZGRNORM=SQRT(ZGRNORM)

!     ----------------------------------------------------------------

!*      7. Increments the gradient
!          -----------------------

      DO JN=1,NSPEC2
        SPOR(JN)=SPOR(JN)+SCALOR*ZSPGR(1,JN)
      ENDDO

!     ----------------------------------------------------------------

!*      8. Prints some information
!          -----------------------

      IDIM=NF3D+NFD2D+NFC2D+NVATOVV
      CALL GATHERCOST1(IDIM,FJBCOST,FJCCOST,ZFJBCOSTG,ZFJCCOSTG)
      ZZFJBCOST=0
      DO JM=0,NSMAX
        ZZFJBCOST=ZZFJBCOST+ZFJBCOSTG(NF3D+IVAR,JM)
      ENDDO
      WRITE(NULOUT,'(''  COSJGOR ====      '')')
      WRITE(UNIT=NULOUT,FMT='(1X,''COST FUNCTION JB = '',E13.7)') IVAR
      WRITE(UNIT=NULOUT,FMT='(1X,''NORM OF JB GRADIENT = '',E13.7)')
     &      ZGRNORM

!     ----------------------------------------------------------------

      RETURN
      END SUBROUTINE COSJGOR
