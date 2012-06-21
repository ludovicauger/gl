      SUBROUTINE SUPHEC(KULOUT)


!**** *SUPHEC - INITIALISES PHYSICAL CONSTANTS OF UNCERTAIN VALUE.
!               WITHIN THE E.C.M.W.F. PHYSICS PACKAGE

!     PURPOSE.
!     --------

!          THIS ROUTINE SETS THE VALUES FOR THE PHYSICAL CONSTANTS USED
!     IN THE PARAMETERIZATION ROUTINES WHENEVER THESE VALUES ARE NOT
!     KNOWN WELL ENOUGH TO FORBID ANY TUNING OR WHENEVER THEY ARE
!     SUBJECT TO AN ARBITRARY CHOICE OF THE MODELLER. THESE CONSTANTS
!     ARE DISTRIBUTED IN COMMON DECKS *YOEXXXX* WHERE XXXX CORRESPONDS
!     TO THE INDIVIDUAL PHYSICAL PARAMETRIZATION

!**   INTERFACE.
!     ----------

!          *SUPHEC* IS CALLED FROM *SUPHY*

!     METHOD.
!     -------

!          NONE.

!     EXTERNALS.
!     ----------

!          *SUECRAD*, *SUCUMF*, *SUVDFS*, *SUVDF*, *SUVEG*, *SUSOIL*
!          *SUECRAD15*, *SUCLOP15*
!          *SUGWD*, *SUCLD*, *SUCOND*, *SUPHLI*, *SUMETHOX*

!     REFERENCE.
!     ----------

!          SEE PHYSICAL ROUTINES FOR AN EXACT DEFINITION OF THE
!     CONSTANTS.

!     AUTHOR.
!     -------
!          J.-J. MORCRETTE  E.C.M.W.F.    91/06/15  ADAPTATION TO I.F.S.

!     MODIFICATIONS
!     -------------
!          MAY 1997 : M. Deque  - Frozen FMR
!          APRIL 1998: C. JAKOB - ADD METHANE OXIDATION
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG
      USE YOMGEM   , ONLY : VBH      ,VAH      ,VP00
      USE YOMCST   , ONLY : RD       ,RV       ,RCPD     ,RCPV     ,
     &            RLVTT    ,RLSTT    ,RLMLT    ,RTT      ,RATM
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,RVTMP2   ,RHOH2O   ,
     &            R5ALVCP  ,R5ALSCP  ,RALVDCP  ,RALSDCP  ,RALFDCP  ,
     &            RTWAT    ,RTBER    ,RTBERCU  ,RTICE    ,RTICECU
      USE YOMPHY   , ONLY : LRAYFM15

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------

      REAL ZPRES(0:NFLEVG),ZPRESF(NFLEVG), ZETA(NFLEVG),ZETAH(0:NFLEVG)


!     ------------------------------------------------------------------

!*         0.2    DEFINING DERIVED CONSTANTS FROM UNIVERSAL CONSTANTS
!                 ---------------------------------------------------


      RVTMP2=RCPV/RCPD-1.
      RHOH2O=RATM/100.
      R2ES=611.21*RD/RV
      R3LES=17.502
      R3IES=22.587
      R4LES=32.19
      R4IES=-0.7
      R5LES=R3LES*(RTT-R4LES)
      R5IES=R3IES*(RTT-R4IES)
      R5ALVCP=R5LES*RLVTT/RCPD
      R5ALSCP=R5IES*RLSTT/RCPD
      RALVDCP=RLVTT/RCPD
      RALSDCP=RLSTT/RCPD
      RALFDCP=RLMLT/RCPD
      RTWAT=RTT
      RTBER=RTT-5.
      RTBERCU=RTT-5.0
      RTICE=RTT-23.
      RTICECU=RTT-23.


!          0.3    INITIALIZE LOOK-UP TABLES FOR THERMODYNAMIC FUNCTIONS
!                 -----------------------------------------------------


!     IF (LESATU) THEN
!???  IF(.NOT.LINTPP) THEN
!        Z5ALVCP=R5LES*RLVTT/RCPD
!        Z5ALSCP=R5IES*RLSTT/RCPD
!        ZALVDCP=RLVTT/RCPD
!        ZALSDCP=RLSTT/RCPD
!        ZTT=100.
!        DO 31 JT=JPTLUCU1,JPTLUCU2
!        ZT=ZTT*1000.
!        IT=ZT
!        IF(ZTT-RTT.GT.0.) THEN
!           ZCVM3=R3LES
!           ZCVM4=R4LES
!           ZCVM5=Z5ALVCP
!           ZLDCP=ZALVDCP
!        ELSE
!           ZCVM3=R3IES
!           ZCVM4=R4IES
!           ZCVM5=Z5ALSCP
!           ZLDCP=ZALSDCP
!        END IF
!        TLUCUC(IT)=ZLDCP
!        TLUCUA(IT)=R2ES*EXP(ZCVM3*(ZTT-RTT)*(1./(ZTT-ZCVM4)))
!        TLUCUB(IT)=ZCVM5*(1./(ZTT-ZCVM4))**2
!        ZTT=ZTT+0.001
!  31    CONTINUE
!???  ENDIF
!     ENDIF


!     ------------------------------------------------------------------
!*         0.5    DEFINE STANDARD ATMOSPHERE VERTICAL CONFIGURATION
!                 -------------------------------------------------


      ZPRES(NFLEVG)=VP00

      CALL GPPRE ( 1 ,1, 1, NFLEVG, VAH, VBH, ZPRES, ZPRESF )

      DO JK=0,NFLEVG
        ZETAH(JK)= ZPRES(JK)/ZPRES(NFLEVG)
      ENDDO
      DO JK=1,NFLEVG
        ZETA(JK)= ZPRESF(JK)/ZPRES(NFLEVG)
      ENDDO

!     ------------------------------------------------------------------

!*         1.     SETTING CONSTANTS FOR DIAGNOSTIC CLOUD SCHEME
!                 ---------------------------------------------


      CALL SUCLD ( NFLEVG , ZETA )

!     ------------------------------------------------------------------

!*         2.     SETTING CONSTANTS FOR LARGE-SCALE CONDENSATION SCHEME
!                 -----------------------------------------------------


      CALL SUCOND ( KULOUT , NFLEVG , ZETA )

!     ------------------------------------------------------------------

!*         3.     SETTING CONSTANTS FOR CONVECTION SCHEME
!                 ---------------------------------------


      CALL SUCUMF

!     ------------------------------------------------------------------

!*         4.     SETTING CONSTANTS FOR GRAVITY WAVE DRAG SCHEME
!                 ----------------------------------------------


      CALL SUGWD (KULOUT, NFLEVG, VAH, VBH )

!     ------------------------------------------------------------------

!*         5.     SETTING CONSTANTS FOR VERTICAL DIFFUSION
!                 ----------------------------------------


      CALL SUVDFS

      CALL SUVDF

!cccc CALL SUVDFD ( NABLPFR, ABLPLL ) cccccccccccccccccccccccccccccccccc

!     ------------------------------------------------------------------

!*         6.     SETTING CONSTANTS FOR SURFACE SCHEME
!                 ------------------------------------


      CALL SUSOIL

      CALL SUVEG

!     ------------------------------------------------------------------

!*         7.     SETTING CONSTANTS FOR RADIATION SCHEME
!                 --------------------------------------


      IF (LRAYFM15) THEN
        CALL SUECRAD15 (KULOUT, NFLEVG, ZETAH )
      ELSE   
        CALL SUECRAD (KULOUT, NFLEVG, ZETAH )
      ENDIF

!     ------------------------------------------------------------------

!*         8.     SETTING CONSTANTS FOR CLOUD OPTICAL PROPERTIES
!                 ----------------------------------------------


      IF (LRAYFM15) THEN
        CALL SUCLOP15
      ELSE
        CALL SUCLOP
      ENDIF 

!     ------------------------------------------------------------------

!*         9.     SETTING CONSTANTS FOR PROGNOSTIC CLOUD SCHEME
!                 ----------------------------------------------


      CALL SUCLDP

!     ------------------------------------------------------------------

!*        10.     SETTING CONSTANTS FOR WAVE COUPLING
!                 -----------------------------------


      CALL SUWCOU

!     ------------------------------------------------------------------
!*         11.   SETTING CONSTANTS FOR LINEARIZED PHYSICS
!                ----------------------------------------


      CALL SUPHLI

!     ------------------------------------------------------------------
!*         12.   SETTING CONSTANTS FOR METHANE OXIDATION
!                ---------------------------------------


      CALL SUMETHOX

!     ------------------------------------------------------------------

      WRITE(UNIT=KULOUT,FMT='('' SUPHEC IS OVER '')')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUPHEC
