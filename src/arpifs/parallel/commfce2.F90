SUBROUTINE COMMFCE2(PEGRID,KNPTE,KNFLDS)

!**** *COMMFCE2* Communicates Forecast error grid parameters - part 2

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *COMMFCE2(..) 

!        Explicit arguments : PEGRID  - data
!        -------------------- KNPTE, KNFLDS  - dimensions

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        L. Isaksen  *ECMWF*

!     Modifications.
!     --------------
!        Original: 96-05-05 
!        Modified: 00-09-01 by D.Dent : MPE to MPL conversion
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMGSTATS, ONLY : LBARRIER_STATS

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY :   NCOMBFLEN
USE YOMTAG   , ONLY : MTAGFCE
USE MPL_MODULE

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KNPTE 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNFLDS 
REAL(KIND=JPRB)                  :: PEGRID(KNPTE*KNFLDS) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM) :: IBFLENR, ICHUNK, ILEN,&
 & IOMASTER, ITAG1, JOFF,IEND,ISIGN  
REAL(KIND=JPRB) :: ZHOOK_HANDLE


IF (LHOOK) CALL DR_HOOK('COMMFCE2',0,ZHOOK_HANDLE)
IF(LBARRIER_STATS)THEN
  CALL GSTATS(776,0)
  CALL MPL_BARRIER(CDSTRING='COMMFCE2:')
  CALL GSTATS(776,1)
ENDIF

IBFLENR=KNPTE*KNFLDS
ICHUNK=MAX(1, NCOMBFLEN/MAX((NPROC-1),1) )
ISIGN=1

IOMASTER=1
ITAG1=MTAGFCE+2

IF (NPROC > 1) THEN

  DO JOFF=1,IBFLENR,ICHUNK
    ILEN=MIN(ICHUNK,IBFLENR-JOFF+1)
    IEND=JOFF+ILEN-1
    CALL GSTATS(665,0)
    CALL MPL_BROADCAST(PEGRID(JOFF:IEND),KROOT=IOMASTER,KTAG=ITAG1, &
     & CDSTRING='COMMFCE2:')  
    CALL GSTATS(665,1)
    CALL GSTATS(743,0)
    CALL MPL_BARRIER(CDSTRING='COMMFCE2:')
    CALL GSTATS(743,1)
  ENDDO

ENDIF

IF (LHOOK) CALL DR_HOOK('COMMFCE2',1,ZHOOK_HANDLE)
END SUBROUTINE COMMFCE2
