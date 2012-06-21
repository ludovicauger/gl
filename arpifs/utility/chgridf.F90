SUBROUTINE CHGRIDF(CDFN,LDLIMDRYQ,KOUT,KGP,KFIRST,KLAST,YD_PB1,YD_PB2)

!**** *CHGRIDF*  - Add or subtract grid-point fields.

!     Purpose.
!     --------
!        To add or subtract two buffer/workfiles.

!**   Interface.
!     ----------
!        *CALL* *CHGRIDF

!        Explicit arguments :      
!        --------------------

!             CDFN    : 'SUB' or 'ADD'
!             LDLIMDRYQ : .TRUE. if humidity increment is to be limited
!             KOUT    : workfile to write to (=1 or 2)
!             KGP     : number of fields
!             KFIRST  : number of first field to add/sub
!             KLAST   : number of last field to add/sub
!             PB1     : Buffer 1
!             PB2     : Buffer 2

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
!        E. Andersson *ECMWF*
!        Based on CPGRIDF by R. El Khatib

!     Modifications.
!     --------------
!        Original   : 96-04-25
!        L. Isaksen : 96-05-05  Adapted for Message Passing
!        A. Simmons : 96-11-25  No increment for low humidity values
!        E. Holm    : 98-06-28  Included ozone
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal code under LRPOLE.
!        E. Holm    : 99-05-03  Prevent increments causing negative ozone
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NPROMA   ,NFLEVG
USE YOMGEM   , ONLY : NGPTOT
USE GRIDPOINT_BUFFERS , ONLY : GRIDPOINT_BUFFER

IMPLICIT NONE

CHARACTER(LEN=3)  ,INTENT(IN)    :: CDFN 
LOGICAL           ,INTENT(IN)    :: LDLIMDRYQ 
INTEGER(KIND=JPIM),INTENT(IN)    :: KOUT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIRST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLAST 
TYPE(GRIDPOINT_BUFFER),INTENT(INOUT) :: YD_PB1 
TYPE(GRIDPOINT_BUFFER),INTENT(INOUT) :: YD_PB2 
REAL(KIND=JPRB) :: ZGP1(NPROMA,KGP),ZGP2(NPROMA,KGP),ZGPOUT(NPROMA,KGP)

INTEGER(KIND=JPIM) :: IBL, IEND,&
 & IPCT, IST, J, JGP, JKGLO  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"

!     ------------------------------------------------------------------

!*       1.    PREAMBLE
!              --------

IF (LHOOK) CALL DR_HOOK('CHGRIDF',0,ZHOOK_HANDLE)
IPCT=1

!*       2.   ADD/SUB GRID-POINT DATA

DMPACKETS_LOOP: DO JKGLO=1,NGPTOT,NPROMA
  IBL=(JKGLO-1)/NPROMA+1
  IST =1
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  CALL SC2RDG(YD_PB1,IPCT,JKGLO,IST,IEND,ZGP1)
  CALL SC2RDG(YD_PB2,IPCT,JKGLO,IST,IEND,ZGP2)

  DO JGP=1,KGP

!*          Fields which are not touched

    IF(JGP < KFIRST .OR. JGP > KLAST) THEN
      DO J=IST,IEND
        ZGPOUT(J,JGP)=ZGP1(J,JGP)
      ENDDO

!*          Humidity

    ELSEIF(JGP >= KFIRST .AND. JGP <= (KFIRST+NFLEVG)) THEN
      IF(CDFN == 'ADD') THEN
        DO J=IST,IEND
          IF((ZGP1(J,JGP) <= -1.0_JPRB).AND.LDLIMDRYQ)THEN
            ZGPOUT(J,JGP)=-1.E-6_JPRB*(1.0_JPRB+ZGP1(J,JGP))
          ELSE
            ZGPOUT(J,JGP)=ZGP1(J,JGP)+ZGP2(J,JGP)
          ENDIF
        ENDDO
      ELSEIF(CDFN == 'SUB') THEN
        DO J=IST,IEND
          IF((ZGP1(J,JGP) < 5.E-6_JPRB).AND.LDLIMDRYQ)THEN
            ZGPOUT(J,JGP)=MIN(-1.0_JPRB,-1.0_JPRB-1.E6_JPRB*ZGP1(J,JGP))
          ELSE
            ZGPOUT(J,JGP)=ZGP1(J,JGP)-ZGP2(J,JGP)
          ENDIF
        ENDDO
      ENDIF

!*          Ozone (assumed to come directly after humidity)

    ELSEIF(JGP >= (KFIRST+NFLEVG+1) .AND. JGP <= KLAST) THEN
      IF(CDFN == 'ADD') THEN
        DO J=IST,IEND
          ZGPOUT(J,JGP)=MAX(1.E-9_JPRB,ZGP1(J,JGP)+ZGP2(J,JGP))
        ENDDO
      ELSEIF(CDFN == 'SUB') THEN
        DO J=IST,IEND
          ZGPOUT(J,JGP)=ZGP1(J,JGP)-ZGP2(J,JGP)
        ENDDO
      ENDIF
    ENDIF
  ENDDO
  
  IF(KOUT == 1) THEN
    CALL SC2WRG(YD_PB1,IPCT,JKGLO,IST,IEND,ZGPOUT)
  ELSEIF(KOUT == 2) THEN
    CALL SC2WRG(YD_PB2,IPCT,JKGLO,IST,IEND,ZGPOUT)
  ENDIF

ENDDO DMPACKETS_LOOP

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CHGRIDF',1,ZHOOK_HANDLE)
END SUBROUTINE CHGRIDF
