      SUBROUTINE CUN1

!**** *CUN1*  - Controls the job to compute unstable modes at level 1

!     Purpose.
!     --------
!           Controls the job at level 1.
!           Compute unstable modes

!**   Interface.
!     ----------
!        *CALL* *CUN1

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.     CUN2   - level 2 control routine for unstable modes
!     ----------     SU1YOM - initialize level 1 commons

!     Reference.
!     ----------
!        ECMWF research department documentation of the
!     "in core model"

!     Author.
!     -------
!        Joseph Tribbia                     *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-10-15
!        Modified by Roberto Buizza 92-02-25
!        Modified by T. Bergot 98-08 : traj full physics for MF
!     ------------------------------------------------------------------

      USE YOMCT1   , ONLY : N1POS    ,N1GDI    ,N1SDI
      USE YOMCT0   , ONLY : LTRAJ 
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMPHY   , ONLY : LMPHYS   ,LNEIGE   ,LCVRA    ,LGWD     ,
     &            LHMTO    ,LNEBCO   ,LNEBN    ,LNEBT    ,LRAY     ,
     &            LSFHYD   ,LSTRA    ,LTHERMO  ,LVDIF
      USE YOMDYN   , ONLY : LFREIN
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL (L)


!     ------------------------------------------------------------------

!*       1.    Initialize YOMCT1.
!              ------------------

      CALL SU1YOM
      N1POS=0
      N1GDI=0
      N1SDI=1
!      ------------------------------------------------------------------

!*       2.    Call level 2 control routine.
!              -----------------------------

!*  2.1 : trajectory computation

      IF (.NOT.LTRAJ) THEN
        IF (.NOT. LECMWF) THEN
          WRITE(NULOUT,'('' >> Sub CUN1 : COMPUTE TRAJECTORY'')')
          CALL CNT2
          LMPHYS=.FALSE.
          LTHERMO=.FALSE.
          LVDIF=.FALSE.
          LRAY=.FALSE.
          LGWD=.FALSE.
          LCVRA=.FALSE.
          LSTRA=.FALSE.
          LSFHYD=.FALSE.
          LNEBT=.FALSE.
          LNEBCO=.FALSE.
          LNEBN=.FALSE.
          LNEIGE=.FALSE.
          LHMTO=.FALSE.
          LFREIN=.FALSE.
        ENDIF
      ELSE
        WRITE(NULOUT,'('' >> Sub CUN1 : READ TRAJECTORY'')')
      ENDIF

!*  2.2 : unstable mode

      CALL CUN2
!      ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CUN1
