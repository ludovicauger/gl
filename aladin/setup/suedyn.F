      SUBROUTINE SUEDYN

!**** *SUEDYN*   - Initialize constants and control for the dynamics
!                          for ALADIN
!     Purpose.
!     --------
!           Initialize YEMDYN, the common that controls the
!           dynamics of the model.



!**   Interface.
!     ----------
!        *CALL* *SUEDYN

!        Explicit arguments :
!        --------------------


!        Implicit arguments :
!        --------------------
!        COMMON YEMDYN

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None


!     Reference.
!     ----------
!        ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------
!        ALADIN/MICECO

!     Modifications.
!     --------------
!        Original : 92-04-30
!        V.Ducrocq (92-07-06)  update frequency of lateral boundary
!        I.Ihasz   (92-11-13)  initialise horizontal diffusion
!        R.Bubnova (94-05-10)  filter post-processed fileds - coeff.
!        R.Bubnova (95-02-03)  cleaning



!     ------------------------------------------------------------------


      USE YOMCT0   , ONLY : LRUBC             
      USE YOMCST   , ONLY : RD       ,RCVD     ,RKAPPA   ,RPI
      USE YOMDIM   , ONLY : NSMAX                            
      USE YOMDYN   , ONLY : TSTEP    ,SITIME   ,RTEMRB
      USE YEMDYN   , ONLY : RBELL1   ,RBELL2   ,NEFRCL   ,TEFRCL,
     &            XKCOEF
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMGEM   , ONLY : VBH      ,VAH      ,RSTRET 
      USE YEMGEO   , ONLY : ELX      ,ELY 
      USE YEMLAP   , ONLY : NCPLN    ,NPNE

      IMPLICIT LOGICAL(L)

#include "nemdyn.h"

!     ------------------------------------------------------------------
!*    1. Set default values
!        ------------------
      TEFRCL=TSTEP
      RBELL1=6.
      RBELL2=6.

!     ------------------------------------------------------------------
!*    2. Modify default value and print the final one
!        --------------------------------------------
      CALL POSNAM(NULNAM,'NEMDYN')
      READ(NULNAM,NEMDYN)

      ZEPS=1.E-12

      IF (TSTEP.GT.ZEPS) THEN
        ZDIV = TEFRCL/TSTEP
        ZREM = ZDIV - REAL(NINT(ZDIV))
        IF(ABS(ZREM).GE.1.E-8) THEN
          WRITE(UNIT=NULOUT,FMT='('' TEFRCL MUST BE A MULTIPLE '',
     &     ''OF TSTEP'')')
          CALL ABOR1
        ELSE
          NEFRCL=NINT(TEFRCL/TSTEP)
        ENDIF
      ELSE
        NEFRCL=1
      ENDIF

      WRITE(UNIT=NULOUT,FMT='(''TEFRCL = '',F15.1,'' RBELL1 = '',
     &  E15.2,'' RBELL2 = '',E15.2)') TEFRCL, RBELL1, RBELL2
!     ------------------------------------------------------------------

!*       3.    SOLVE INVERSE HELMHOLTZ EQUATION
!              --------------------------------

      SITIME=-1
      CALL SUEHEL(0)

!     ------------------------------------------------------------------

!*       4.    INITIALIZE HORIZONTAL DIFFUSION.
!              --------------------------------

      CALL SUEHDF

!     ------------------------------------------------------------------

!*       5.    INITIALIZE RADIATIVE UPPER BDY CONDICITON COEFF.
!              ------------------------------------------------

      IF (LRUBC) THEN
        IF ((ABS(VBH(0)).GT.ZEPS).OR.(ABS(VBH(1)).GT.ZEPS)) THEN
          WRITE(NULOUT,*) 'VBH(0).NE.0..OR.VBH(1).NE.0 IS IN ',
     &     'CONTRADICTION WITH UPPER BOUNDARY CONDITION (LRUBC)'
          CALL ABOR1('SUEDYN : ABOR1 CALLED')
        ENDIF
        ZDELTA=2.+RCVD/RD
        ZPRETP=(VAH(1)*(2+ZDELTA**2)-
     &        SQRT(VAH(1)**2*(2+ZDELTA**2)**2-4*VAH(1)**2))/2
        ZXXX=2*ZPRETP*RPI      *RSTRET/(RKAPPA *RD    *RTEMRB)**0.5
        DO JN=0,NSMAX
          DO JM=0,NCPLN(JN)-1
            XKCOEF(NPNE(JN)+JM)=-1*ZXXX*((JM/ELX)**2+(JN/ELY)**2)**0.5
          ENDDO
        ENDDO
      ENDIF
      RETURN
      END SUBROUTINE SUEDYN
