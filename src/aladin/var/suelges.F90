SUBROUTINE SUELGES(YDGEOMETRY,YD_JB_STRUCT)

!      SUELGES - Allocate arrays used in computation of first
!                guess constraint - LELAM case

!     Purpose: Allocate background-related arrays for Jb and for Canari OI.
!     -------

!     Interface: called from SU0YOMB
!     ---------

!     Author: M. SIROKA (GMAP/EXT) after SUALGES
!     ------

!     Modifications:
!     -------------
!     M. Siroka                   98/05/12  - Original
!     M.Hamrud                    01-Oct-2003 CY28 Cleaning
!     R. El Ouaraini / L. Berre   18-Feb-2004 Bi-Fourier f for beta-plane
!     A.Bogatchev : 25-Oct-2007 removing of severe breaks of coding rools
!     T. Montmerle: May 2011      oopsimization
!     B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     T. Montmerle: Aug. 2019 - Add YD_JB_STRUCT as argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF    ,LSIMOB
USE YOMJG    , ONLY : TYPE_JB_STRUCT

!     ------------------------------------------------------------------

IMPLICIT NONE
TYPE(GEOMETRY)       , INTENT(INOUT) :: YDGEOMETRY
TYPE(TYPE_JB_STRUCT) ,INTENT(INOUT)  :: YD_JB_STRUCT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUELGES',0,ZHOOK_HANDLE)

ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
 & NSMAX=>YDGEOMETRY%YRDIM%NSMAX, NSPEC2=>YDGEOMETRY%YRDIM%NSPEC2)
!     ------------------------------------------------------------------

!     ------------------------------------------------------------------
!     1. Allocate arrays for variational background constraint Jb
!        --------------------------------------------------------

IF( (ABS(NCONF)/100 == 1.AND..NOT.LSIMOB).OR.NCONF/100 == 6&
   & .OR.NCONF/100 == 8 )  THEN  

!         1.1 Definition of the balance constraint

  ALLOCATE(YD_JB_STRUCT%JB_DATA%SHUM(NFLEVG,3*NFLEVG+1,0:NSMAX))
  ALLOCATE(YD_JB_STRUCT%JB_DATA%BFACT(NSPEC2))
  WRITE(NULOUT,9990) 'SHUM     ',SIZE(YD_JB_STRUCT%JB_DATA%SHUM), &
                             &  SHAPE(YD_JB_STRUCT%JB_DATA%SHUM)
  WRITE(NULOUT,9990) 'BFACT    ',SIZE(YD_JB_STRUCT%JB_DATA%BFACT), &
                             &  SHAPE(YD_JB_STRUCT%JB_DATA%BFACT)

  IF (YD_JB_STRUCT%CONFIG%LJBBALBETA) THEN
    ALLOCATE(YD_JB_STRUCT%JB_DATA%SCORI_R(-NSMAX:NSMAX))
    ALLOCATE(YD_JB_STRUCT%JB_DATA%SCORI_I(-NSMAX:NSMAX))
    WRITE(NULOUT,9990) 'SCORI_R ',SIZE(YD_JB_STRUCT%JB_DATA%SCORI_R), &
                           &     SHAPE(YD_JB_STRUCT%JB_DATA%SCORI_R)
    WRITE(NULOUT,9990) 'SCORI_I ',SIZE(YD_JB_STRUCT%JB_DATA%SCORI_I), &
                           &     SHAPE(YD_JB_STRUCT%JB_DATA%SCORI_I)
  ENDIF

ENDIF

!     ------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUELGES',1,ZHOOK_HANDLE)
END SUBROUTINE SUELGES
