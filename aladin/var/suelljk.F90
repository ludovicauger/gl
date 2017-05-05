SUBROUTINE SUELLJK(YDGEOMETRY,YDDIMF,KULOUT)

!**** *SUELLJK*  - Allocate tables for Jk norms & gradients
!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUELLJK

!        Explicit arguments :
!        --------------------
!        KULOUT:  logical unit used for output

!        Implicit arguments :  
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!         Vincent Guidard & Claude Fischer *CNRM/GMAP*

!     Modifications.
!     --------------
!        Original :    01-Apr-2004
!        K. Yessad (Jan 2010): remove useless variables.
!        B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK

USE YOMDIMF  , ONLY : TDIMF
USE YEMJK     ,ONLY : FJKNORM2 ,FJKNORM3 ,&
 &VAJKGRAVOR  ,VAJKGRADIV      ,VAJKGRAT ,VAJKGRAQ ,VAJKGRASP  

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
TYPE(TDIMF)    ,INTENT(INOUT)    :: YDDIMF
INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ILEN
LOGICAL :: LLALLOC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUELLJK',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE( &
 & NFD2D=>YDDIMF%NFD2D, NS3D=>YDDIMF%NS3D, &
 & NSPEC2=>YDDIM%NSPEC2, NMSMAX=>YDDIM%NMSMAX, &
 & NFLSUR=>YDDIMV%NFLSUR)
!     ------------------------------------------------------------------

WRITE(KULOUT,9000)'SUELLJK- Initialization of the Jk at level 2'&
 & ,'Memory allocation for the gradients'  
9000 FORMAT(//,8X,A,/,17X,A)

!     1. Memory allocation
!     1.1 For the gradients

LLALLOC = ALLOCATED(VAJKGRAVOR )
IF(.NOT.LLALLOC) THEN
  ILEN = NFLSUR*NSPEC2
  WRITE(KULOUT,*)'  SUELLJK-  allocating VAJKGRAVOR. Length = ',ILEN
  ALLOCATE(VAJKGRAVOR(NFLSUR,NSPEC2))
ENDIF
VAJKGRAVOR = 0.0_JPRB

LLALLOC = ALLOCATED(VAJKGRADIV )
IF(.NOT.LLALLOC) THEN
  ILEN = NFLSUR*NSPEC2
  WRITE(KULOUT,*)'  SUELLJK-  allocating VAJKGRADIV. Length = ',ILEN
  ALLOCATE(VAJKGRADIV(NFLSUR,NSPEC2))
ENDIF
VAJKGRADIV = 0.0_JPRB

LLALLOC = ALLOCATED(VAJKGRAT )
IF(.NOT.LLALLOC) THEN
  ILEN = NFLSUR*NSPEC2
  WRITE(KULOUT,*)'  SUELLJK-  allocating VAJKGRAT. Length = ',ILEN
  ALLOCATE(VAJKGRAT(NFLSUR,NSPEC2))
ENDIF
VAJKGRAT = 0.0_JPRB

LLALLOC = ALLOCATED(VAJKGRAQ )
IF(.NOT.LLALLOC) THEN
  ILEN = NFLSUR*NSPEC2
  WRITE(KULOUT,*)'  SUELLJK-  allocating VAJKGRAQ. Length = ',ILEN
  ALLOCATE(VAJKGRAQ(NFLSUR,NSPEC2))
ENDIF
VAJKGRAQ = 0.0_JPRB

LLALLOC = ALLOCATED(VAJKGRASP )
IF(.NOT.LLALLOC) THEN
  ILEN = NSPEC2
  WRITE(KULOUT,*)'  SUELLJK-  allocating VAJKGRASP. Length = ',ILEN
  ALLOCATE(VAJKGRASP(NSPEC2))
ENDIF
VAJKGRASP = 0.0_JPRB

!     1.2 For the norms

LLALLOC = ALLOCATED(FJKNORM2)
IF(.NOT.LLALLOC) THEN
  ILEN = (NMSMAX+1)*NFD2D
  WRITE(KULOUT,*)'  SUELLJK -  allocating FJKNORM2. Length = ',ILEN
  ALLOCATE(FJKNORM2(0:NMSMAX,NFD2D))
ENDIF

LLALLOC = ALLOCATED(FJKNORM3)
IF(.NOT.LLALLOC) THEN
  ILEN = (NMSMAX+1)*NS3D*NFLSUR
  WRITE(KULOUT,*)'  SUELLJK -  allocating FJKNORM3. Length = ',ILEN
  ALLOCATE(FJKNORM3(NFLSUR,0:NMSMAX,NS3D))
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUELLJK',1,ZHOOK_HANDLE)
END SUBROUTINE SUELLJK
