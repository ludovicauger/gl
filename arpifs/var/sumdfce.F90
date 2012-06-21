SUBROUTINE SUMDFCE

!**** *SUMDFCE*  - CALCULATE HORIZONTAL PATTERN OF BACKGROUND ERROR

!     PURPOSE.
!     --------

!        CALCULATE THE HORIZONTAL PATTERN OF BACKGROUND ERROR, FGMWNE.
!        THE STANDARD DEVIATION OF BACKGROUND ERROR IS: FGMWNE*FCEMN

!**   INTERFACE.
!     ----------

!        *CALL* *SUMDFCE()*

!     METHOD.
!     -------

!     The pressure weighted vertical integral of the background errors is
!     calculated and then normalized so that its area weighted average is
!     one.

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        W. HECKLEY    *ECMWF*

!     MODIFICATIONS.
!     --------------

!        Bill Heckley  15:10:91 - Use of MIOLIB for IO on fc error files
!        and Mats Hamrud
!        Bill Heckley  20:11:91 - largely re-written for efficiency
!        Bill Heckley  04:02:92 - Change record order on MIOfile and add
!                             provision for both height and temperature
!                             (both filled with height for the moment).
!        Bill Heckley  19:05:93 - Consistency between P and u,v cov.
!        Erik Andersson 15:06:94- Use the pattern of the level 18 height
!              sigma-b, normalize it, assign the magnitude at each
!              level as given from the covariance statistics, 
!        Mike Fisher 26:10:95 Use mass-weighted vertically averaged
!              variances instead of level 18 to specify the horizontal
!              pattern of sigma-b.
!        Lars Isaksen  05:05:96 - Adapted for Message Passing
!        Mike Fisher 01-08-96 - Weight vertical integral using FCEMN
!                               rather than pressure
!        Mike Fisher 19-12-96 - ZFACHR restricted to tropics
!        Mike Fisher 19-12-96 - Use GAW for grid box area
!        Mike Fisher 19-12-96 - Set FGMWNE constant if LCFCE==.t.
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDGENL   ,&
            &NFLEVG   ,NPROMA
USE YOMCST   , ONLY : RPI
USE YOMGEM   , ONLY : NSTAGP   ,NGPTOT   ,NGPTOTG
USE YOMLEG   , ONLY : RLATI
USE YOMLUN   , ONLY : NULOUT
USE YOMJG    , ONLY : LUVPAT   ,LCFCE    ,FCEMN    ,FGMWNE  ,NOFCEF
USE YOMFCEB  , ONLY : NFCEBVO  ,NFCEBZ   ,FCEBUF
USE YOMMP    , ONLY : MYSETB   ,NSTA     ,NONL     ,NPTRFLOFF
USE YOMGC    , ONLY : GAW
USE MPL_MODULE


IMPLICIT NONE

REAL_B,TARGET  :: ZFCE   (NPROMA,NOFCEF)
REAL_B,POINTER :: ZFCEVO (:,:)
REAL_B,POINTER :: ZFCEHGT(:,:)

REAL_B, ALLOCATABLE :: ZFGMWNE(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDUM, IEND, IENDC, IENDROW, ILAT, ILON, IMAXRECS,&
             &IN, IOFF, IPCT, IREADS, IROF, IST, ISTC, &
             &ISTROW, IVAR, IX, JJPCT, JK, JKGLO, JKT, &
             &JLAT, JLATLOC, JLEV, JLON

!     LOCAL REAL SCALARS
REAL_B :: ZDA, ZDUM, ZDX, ZLAT, ZSUMA, ZSUMP, ZVAR


INTERFACE
#include "sc2rdg.h"
#include "gatherbdy.h"
END INTERFACE


!     ------------------------------------------------------------------

!*    0.2   Vertically integrate height or vorticity, and normalize it.
!           -----------------------------------------------------------

IF (LUVPAT) THEN
  ZFCEVO  => ZFCE(:,NFCEBVO+1:NFCEBVO+NFLEVG)
ELSE
  ZFCEHGT => ZFCE(:,NFCEBZ +1:NFCEBZ +NFLEVG)
ENDIF

IVAR=3
ZSUMP=0.0_JPRB
ZSUMA=0.0_JPRB
IN=0


IF (LCFCE) THEN
  DO JKT=1,NGPTOT
    FGMWNE(JKT)=_ONE_
  ENDDO
ELSE

!--- LOOP OVER LATITUDES

  IPCT=1

  MESSP_LOOP : DO JKGLO=1,NGPTOT,NPROMA
    ISTC=1
    IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
    CALL SC2RDG(FCEBUF,IPCT,JKGLO,ISTC,IENDC,ZFCE)

!--- LOOP OVER NPROMA PACKAGE (Message Passing version)

    DO JK=ISTC,IENDC

!--- WEIGHTED SUM OVER LEVELS (Message Passing version)

      FGMWNE(JKGLO-1+JK) = _ZERO_
      
      DO JLEV=1,NFLEVG
        IF (LUVPAT) THEN
          ZVAR = (ZFCEVO(JK,JLEV)/FCEMN%VO(JLEV))**2
        ELSE
          ZVAR = (ZFCEHGT(JK,JLEV)/FCEMN%Z(JLEV))**2
        ENDIF
        FGMWNE(JKGLO-1+JK) = FGMWNE(JKGLO-1+JK) + ZVAR
      ENDDO

!--- WEIGHT WITH GRIDBOX AREA

      ZDA   = GAW(JKGLO-1+JK)
      FGMWNE(JKGLO-1+JK) = FGMWNE(JKGLO-1+JK)*ZDA
      ZSUMA = ZSUMA + ZDA
    ENDDO
  ENDDO  MESSP_LOOP

!--- GATHER THE GLOBAL SUM OF AREA OVER ALL GRIDBOXES (SAFETY CHECK)

  IF (NPROC > 1) THEN
    CALL MPL_ALLREDUCE(ZSUMA,'SUM',LDREPROD=.FALSE.)
  ENDIF

  IF (ABS(ZSUMA-_ONE_) > 1e-5_JPRB) THEN
    WRITE (NULOUT,*) 'ERROR IN SUMDFCE: GLOBAL SUM OF GAW<>1'
    CALL ABOR1 ('ERROR IN SUMDFCE: GLOBAL SUM OF GAW<>1')
  ENDIF

! NORMALIZE SO THAT FGMWNE BECOMES A HORIZONTAL INDEX OF FC ERROR
! THIS IS ONLY DONE FOR THIS PE'S GRID POINTS BASED ON THE GLOBAL ZSUM.

  IF (NPROC > 1) THEN
    ALLOCATE(ZFGMWNE(NGPTOTG))
    CALL GATHERBDY(FGMWNE,ZFGMWNE)
    ZSUMP = SUM (ZFGMWNE(1:NGPTOTG))
    DEALLOCATE(ZFGMWNE)
  ELSE
    ZSUMP = SUM (FGMWNE(1:NGPTOTG))
  ENDIF

  FGMWNE(:)=SQRT(FGMWNE(:)/GAW(:)/ZSUMP)
ENDIF


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUMDFCE
