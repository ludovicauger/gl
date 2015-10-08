SUBROUTINE RDSLTRAJ2(YDDIM,KSTA,KEND,PTRAJ_SLAG,&
 & PUT95,PVT95,PSPNLT95,PUL95,PVL95,&
 & PSPL95,PUL05,PVL05,PSPL05,&
 & PURL05,PVRL05,PURL5,PVRL5,PUSI5,PVSI5,&
 & PUT15,PVT15)   

!**** *RDSLTRAJ2* - Read in the trajectory at t-dt from work file
!                   (shallow-water version)

!     Purpose.  Read in the trajectory at t-dt from work file
!     (For use in tangent-linear and adjoint of semi-Lagrangian)

!**   Interface.
!     ----------
!        *CALL* *RDSLTRAJ2(...)*

!        Explicit arguments :  
!        --------------------  KSTA    - start adress         (input)
!                              KEND    - end adress           (input)
!                              PTRAJ_SLAG - stored trajectory quantity (input)
!                              PUT95 to PVT15: the trajectory read (output)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Clive Temperton  *ECMWF* (after RDPHTRAJ)
!      Original : 99-01-21

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      F. Vana       28-Nov-2013 : Redesigned trajectory handling
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!        ------------------------------------------------------------------

USE YOMDIM   , ONLY : TDIM
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMVWRK  , ONLY : NTRSLTYPE
USE YOMTRAJ  , ONLY : TRAJ_SLAG_TYPE,  LPRTTRAJ
USE YOMLUN   , ONLY : NULOUT

!        ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIM) , INTENT(INOUT) :: YDDIM
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
TYPE(TRAJ_SLAG_TYPE),INTENT(IN)  :: PTRAJ_SLAG
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUT95(YDDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVT95(YDDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPNLT95(YDDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUL95(YDDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVL95(YDDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPL95(YDDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUL05(YDDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVL05(YDDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPL05(YDDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PURL05(YDDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVRL05(YDDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PURL5(YDDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVRL5(YDDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUSI5(YDDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVSI5(YDDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUT15(YDDIM%NPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVT15(YDDIM%NPROMA)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RDSLTRAJ2',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YDDIM%NPROMA)

!*       1.    READ IN SL QUANTITIES
!              ---------------------

IF     (NTRSLTYPE == 1) THEN
  PUT95(KSTA:KEND)    = PTRAJ_SLAG%PUT95(KSTA:KEND)   
  PVT95(KSTA:KEND)    = PTRAJ_SLAG%PVT95(KSTA:KEND)   
  PSPNLT95(KSTA:KEND) = PTRAJ_SLAG%PSPNLT95(KSTA:KEND)
ELSEIF (NTRSLTYPE == 2) THEN
  PUL95(KSTA:KEND)    = PTRAJ_SLAG%PUL95(KSTA:KEND,1) 
  PVL95(KSTA:KEND)    = PTRAJ_SLAG%PVL95(KSTA:KEND,1) 
  PSPL95(KSTA:KEND)   = PTRAJ_SLAG%PSPL95(KSTA:KEND)  
  PUL05(KSTA:KEND)    = PTRAJ_SLAG%PUL05(KSTA:KEND,1) 
  PVL05(KSTA:KEND)    = PTRAJ_SLAG%PVL05(KSTA:KEND,1) 
  PSPL05(KSTA:KEND)   = PTRAJ_SLAG%PSPL05(KSTA:KEND)  
  PURL05(KSTA:KEND)   = PTRAJ_SLAG%PURL05(KSTA:KEND,1)
  PVRL05(KSTA:KEND)   = PTRAJ_SLAG%PVRL05(KSTA:KEND,1)
  PURL5(KSTA:KEND)    = PTRAJ_SLAG%PURL5(KSTA:KEND,1) 
  PVRL5(KSTA:KEND)    = PTRAJ_SLAG%PVRL5(KSTA:KEND,1) 
  PUSI5(KSTA:KEND)    = PTRAJ_SLAG%PUSI5(KSTA:KEND)   
  PVSI5(KSTA:KEND)    = PTRAJ_SLAG%PVSI5(KSTA:KEND)   
  PUT15(KSTA:KEND)    = PTRAJ_SLAG%PUT15(KSTA:KEND,1) 
  PVT15(KSTA:KEND)    = PTRAJ_SLAG%PVT15(KSTA:KEND,1) 
ENDIF

IF (LPRTTRAJ.AND.PTRAJ_SLAG%LASTCHUNK) WRITE(NULOUT,*)'GREPTRAJ READ TRAJ_SLAG in RDSLTRAJ2'

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('RDSLTRAJ2',1,ZHOOK_HANDLE)
END SUBROUTINE RDSLTRAJ2
