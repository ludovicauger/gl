SUBROUTINE RDPHTRAJTM_NL (KSTA,KEND,PTRAJ_PHYS,&
 & PKTROV,PKUROV,&
 & PCDROV,PCHROV,PRAPGWD,&
 & PQL,PQI,PQR,PQS,PLIQCVPPKF,PNEBCVPPKF)

!     Purpose.  Read out the trajectory of phys.tendencies 
!               to work file

!**   Interface.
!     ----------
!        *CALL* *RDPHTRAJTM_NL(...)*

!        Explicit arguments :  
!        --------------------  KSTA    - start adress         (input)
!                              KEND    - end adress           (input)
!                              PTRAJ_PHYS - trajectory        (input)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!      F. Bouyssel  *METEO-FRANCE*   2000-03-09

!     Modifications.
!     --------------
!      Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      O.Riviere     Feb 11 Storage of tendencies for QL/QI+cvection trigger
!      R. El Khatib  21-Apr-2011 Use emptb3 for 3D fields
!      O.Riviere     June 11 Additional storage of Qr/s/l/i if needed
!      F. Vana  28-Nov-2013 : Redesigned trajectory handling
!        ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMSIMPHL, ONLY : YRSIMPHL
USE YOMTRAJ  , ONLY : TRAJ_PHYS_TYPE, LPRTTRAJ
USE YOMLUN   , ONLY : NULOUT

IMPLICIT NONE

!        ------------------------------------------------------------------

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
TYPE (TRAJ_PHYS_TYPE),INTENT(IN) :: PTRAJ_PHYS
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PKTROV(YRDIM%NPROMA,YRDIMV%NFLEVG+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PKUROV(YRDIM%NPROMA,YRDIMV%NFLEVG+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRAPGWD(YRDIM%NPROMA,YRDIMV%NFLEVG+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQL(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQI(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQR(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQS(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLIQCVPPKF(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNEBCVPPKF(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCDROV(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCHROV(YRDIM%NPROMA) 

!        ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!        ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RDPHTRAJTM_NL',0,ZHOOK_HANDLE)
ASSOCIATE(LTRAJRAIN=>YRSIMPHL%LTRAJRAIN, LNEBCVPPKF=>YRSIMPHL%LNEBCVPPKF, &
 & LTRAJCOND=>YRSIMPHL%LTRAJCOND)
!        ------------------------------------------------------------------

!*       1.    READ OUT GRIDPOINT ARRAY.
!              --------------------------

IF (LTRAJRAIN) THEN
  PQR(KSTA:KEND,1:YRDIMV%NFLEVG)=PTRAJ_PHYS%PQRMF(KSTA:KEND,1:YRDIMV%NFLEVG)
  PQS(KSTA:KEND,1:YRDIMV%NFLEVG)=PTRAJ_PHYS%PQSMF(KSTA:KEND,1:YRDIMV%NFLEVG)
ENDIF
IF (LTRAJCOND) THEN
  PQL(KSTA:KEND,1:YRDIMV%NFLEVG)=PTRAJ_PHYS%PQLMF(KSTA:KEND,1:YRDIMV%NFLEVG)
  PQI(KSTA:KEND,1:YRDIMV%NFLEVG)=PTRAJ_PHYS%PQIMF(KSTA:KEND,1:YRDIMV%NFLEVG)
ENDIF
IF (LNEBCVPPKF) THEN
  PLIQCVPPKF(KSTA:KEND,1:YRDIMV%NFLEVG)=PTRAJ_PHYS%PLIQCVPPKFMF(KSTA:KEND,1:YRDIMV%NFLEVG)
  PNEBCVPPKF(KSTA:KEND,1:YRDIMV%NFLEVG)=PTRAJ_PHYS%PNEBCVPPKFMF(KSTA:KEND,1:YRDIMV%NFLEVG)
ENDIF

PKTROV(KSTA:KEND,1:YRDIMV%NFLEVG+1)=PTRAJ_PHYS%PKTROVMF(KSTA:KEND,1:YRDIMV%NFLEVG+1)
PKUROV(KSTA:KEND,1:YRDIMV%NFLEVG+1)=PTRAJ_PHYS%PKUROVMF(KSTA:KEND,1:YRDIMV%NFLEVG+1)
PRAPGWD(KSTA:KEND,1:YRDIMV%NFLEVG+1)=PTRAJ_PHYS%PRAPGWDMF(KSTA:KEND,1:YRDIMV%NFLEVG+1)

PCDROV(KSTA:KEND)=PTRAJ_PHYS%PCDROVMF(KSTA:KEND)
PCHROV(KSTA:KEND)=PTRAJ_PHYS%PCHROVMF(KSTA:KEND)

IF (LPRTTRAJ.AND.PTRAJ_PHYS%LASTCHUNK) WRITE(NULOUT,*)'GREPTRAJ READ TRAJ_PHYS in RDPHTRAJTM_NL'
!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('RDPHTRAJTM_NL',1,ZHOOK_HANDLE)
END SUBROUTINE RDPHTRAJTM_NL
