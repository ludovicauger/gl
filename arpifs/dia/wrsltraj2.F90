SUBROUTINE WRSLTRAJ2(YDDIM,KSTA,KEND,PTRAJ_SLAG,&
 & PUT95,PVT95,PSPNLT95,PUL95,PVL95,&
 & PSPL95,PUL05,PVL05,PSPL05,&
 & PURL05,PVRL05,PURL5,PVRL5,PUSI5,PVSI5,&
 & PUT15,PVT15)  

!**** *WRSLTRAJ2* - Write out the trajectory at t-dt to work file
!                   (shallow-water version)

!     Purpose.  Write out the trajectory at t-dt to work file
!     (For use in tangent-linear and adjoint of semi-Lagrangian)

!**   Interface.
!     ----------
!        *CALL* *WRSLTRAJ2(...)*

!        Explicit arguments :  
!        --------------------  KSTA    - start adress         (input)
!                              KEND    - end adress           (input)
!                              PTRAJ_SLAG - structure to handle trajectory (output)
!                              PUT95 a PVT15: trajectory to be written (input)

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
!        Clive Temperton  *ECMWF* (after WRPHTRAJ)

!     Modifications.
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        F. Vana       23-Oct-2013 Rewritten to fit the new trajectory code
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!        ------------------------------------------------------------------

USE YOMDIM   , ONLY : TDIM
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMVWRK  , ONLY : NTRSLTYPE
USE YOMTRAJ  , ONLY : TRAJ_SLAG_TYPE, LPRTTRAJ
USE YOMLUN   , ONLY : NULOUT

!        ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIM) , INTENT(INOUT) :: YDDIM
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
TYPE(TRAJ_SLAG_TYPE), INTENT(INOUT) :: PTRAJ_SLAG
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT95(YDDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT95(YDDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPNLT95(YDDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL95(YDDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL95(YDDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPL95(YDDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL05(YDDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL05(YDDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPL05(YDDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL05(YDDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL05(YDDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL5(YDDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL5(YDDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSI5(YDDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSI5(YDDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT15(YDDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT15(YDDIM%NPROMA) 

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRSLTRAJ2',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YDDIM%NPROMA)

!*       1.    WRITE OUT SL QUANTITIES
!              -----------------------

IF     (NTRSLTYPE == 1) THEN
  PTRAJ_SLAG%PUT95(KSTA:KEND)   =PUT95(KSTA:KEND)
  PTRAJ_SLAG%PVT95(KSTA:KEND)   =PVT95(KSTA:KEND)
  PTRAJ_SLAG%PSPNLT95(KSTA:KEND)=PSPNLT95(KSTA:KEND)
ELSEIF (NTRSLTYPE == 2) THEN
  PTRAJ_SLAG%PUL95(KSTA:KEND,1) =PUL95(KSTA:KEND)
  PTRAJ_SLAG%PVL95(KSTA:KEND,1) =PVL95(KSTA:KEND)
  PTRAJ_SLAG%PSPL95(KSTA:KEND)  =PSPL95(KSTA:KEND)
  PTRAJ_SLAG%PUL05(KSTA:KEND,1) =PUL05(KSTA:KEND)
  PTRAJ_SLAG%PVL05(KSTA:KEND,1) =PVL05(KSTA:KEND)
  PTRAJ_SLAG%PSPL05(KSTA:KEND)  =PSPL05(KSTA:KEND)
  PTRAJ_SLAG%PURL05(KSTA:KEND,1)=PURL05(KSTA:KEND)
  PTRAJ_SLAG%PVRL05(KSTA:KEND,1)=PVRL05(KSTA:KEND)
  PTRAJ_SLAG%PURL5(KSTA:KEND,1) =PURL5(KSTA:KEND)
  PTRAJ_SLAG%PVRL5(KSTA:KEND,1) =PVRL5(KSTA:KEND)
  PTRAJ_SLAG%PUSI5(KSTA:KEND)   =PUSI5(KSTA:KEND)
  PTRAJ_SLAG%PVSI5(KSTA:KEND)   =PVSI5(KSTA:KEND)
  PTRAJ_SLAG%PUT15(KSTA:KEND,1) =PUT15(KSTA:KEND)
  PTRAJ_SLAG%PVT15(KSTA:KEND,1) =PVT15(KSTA:KEND)
ENDIF

IF (LPRTTRAJ.AND.PTRAJ_SLAG%LASTCHUNK) WRITE(NULOUT,*)'GREPTRAJ STORE TRAJ_SLAG in WRSLTRAJ2'

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('WRSLTRAJ2',1,ZHOOK_HANDLE)
END SUBROUTINE WRSLTRAJ2
