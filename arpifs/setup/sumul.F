      SUBROUTINE SUMUL(KULOUT)

!**** *SUMUL*   - Initialize control of the multitasking

!     Purpose.
!     --------
!           Initialize YOMMUL, the common that controls the
!           multitasking.
!**   Interface.
!     ----------
!        *CALL* *SUMUL(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMMUL

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE documentation

!     Author.
!     -------
!        Philippe Courtier  *DMN*

!     Modifications.
!     --------------
!        Original : 90-07-14
!        D.Dent   : 92-06-25   MAXCPU limits
!        M.Hamrud : 93-10-29 Explicit stack size for ALL taskstarts
!     ------------------------------------------------------------------


      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMDIM   , ONLY : NFLEVG   ,NSMAX
      USE YOMCT0   , ONLY : NTASKS   ,LMLTSK   ,LMULC2
      USE YOMMUL   , ONLY : NTSKCA   ,NVEROU   ,NTSKCAP  ,NSTKSZ   ,
     &            NSTKINC

      IMPLICIT LOGICAL(L)
      CHARACTER*8 CLWORD

#include "nammul.h"
!     ------------------------------------------------------------------

!     1. Multi-tasking setup.
!     -----------------------


!*       1.1  MULTI-TASKING LOCKS
      IF(LMLTSK) THEN
        CALL LOCKASGN(NVEROU)
      ENDIF

!*       1.2  TASK TUNING
      IF(LMLTSK) THEN
        IF(LMULC2) THEN
          CALL TSKTUNE('MAXCPU',MIN(5,NTASKS))
          CALL TSKTUNE('EVENTERR',1)
        ENDIF   
      ENDIF

!*       1.3  STACK SIZES AND INCREMENTS FOR SLAVE TASKS
      IF(LMULC2) THEN
        NTSKCAP=3
      ELSE
        NTSKCAP=7
      ENDIF
      NSTKINC=0      
      NSTKSZ =385*NFLEVG*NSMAX 
      IF(NSMAX.LE.319) THEN
        IF(NFLEVG.EQ.19) THEN
          NSTKSZ=2900000
        ELSEIF(NFLEVG.EQ.31) THEN
          NSTKSZ=2900000
        ELSEIF(NFLEVG.EQ.43) THEN
          NSTKSZ=2900000
        ENDIF   
      ENDIF           
      IF(NSMAX.LE.159) THEN
        IF(NFLEVG.EQ.19) THEN
          NSTKSZ=1050000
        ELSEIF(NFLEVG.EQ.31) THEN
          NSTKSZ=1550000
        ELSEIF(NFLEVG.EQ.43) THEN
          NSTKSZ=2150000
        ENDIF   
      ENDIF   
      IF(NSMAX.LE.63) THEN
        IF(NFLEVG.EQ.19) THEN
          NSTKSZ=700000
        ELSEIF(NFLEVG.EQ.31) THEN
          NSTKSZ=980000
        ELSEIF(NFLEVG.EQ.43) THEN
          NSTKSZ=1400000
        ENDIF   
      ENDIF   
      IF(NSMAX.LE.42) THEN
        NSTKSZ=470000
      ENDIF   
      IF(NSMAX.LE.21) THEN
        NSTKSZ=400000
      ENDIF   

      ISTKSZ=0
      ISTKINC=0
      CALL POSNAM(NULNAM,'NAMMUL')
      READ(NULNAM,NAMMUL)      
      IF(ISTKSZ.GT.0) THEN
        NSTKSZ=ISTKSZ
      ENDIF
      IF(ISTKINC.GT.0) THEN
        NSTKINC=ISTKINC
      ENDIF      
      WRITE(NULOUT,'('' SUMUL PRINTOUT'')')
      WRITE(NULOUT,'(A,I8,A,I8)') 
     & ' STACK SIZE FOR SLAVE TASKS - NSTKSZ =',NSTKSZ, 
     & ' INCREMENT - NSTKINC =',NSTKINC

!*       INITIALIXZE TASK CONTROL ARRAY     

      IF(LMLTSK) THEN
        DO JROC=1,NTASKS
          NTSKCA(1,JROC)=NTSKCAP
          NTSKCA(3,JROC)=JROC
          CLWORD='STACKSZW'
          READ(CLWORD,'(A8)') NTSKCA(4,JROC)
          NTSKCA(5,JROC)=NSTKSZ
          CLWORD='STACKINW'
          READ(CLWORD,'(A8)') NTSKCA(6,JROC)
          NTSKCA(7,JROC)=NSTKINC
        ENDDO
      ENDIF    

! ---------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUMUL
