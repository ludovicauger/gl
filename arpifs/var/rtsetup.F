      SUBROUTINE RTSETUP(KNSAT,KIDSAT,KLEV,PLEVS)

!**** *RTSETUP* - SET UPS FOR TOVS RAD. TRANSFER CODE

!     PURPOSE.
!     -------
!     SET UP CONSTANTS FOR TOVS RADIATIVE TRANSFER CODE
!     1) READS IN REGRESSION COEFFICIENTS FOR EXTRAPOLATION TO 000.1 mb
!     2) OPENS REQUIRED TRANSMITTANCE FILES
!     3) RETURNS F00.M00. PRESSURE LEVEL INFORMATION
!     4) SETS UP DUMMY CLOUD AND EMISSIVITY PARAMETERS

!**   INTERFACE.
!**   ---------
!**   *CALL* * RTSETUP(KNSAT,KIDSAT,KLEV,PLEVS)*  (FROM SURAD)
!**         KNSAT: NO. OF SATELLITES (input)
!**         KIDSAT:LIST OF SATELLITE ID, eg. 10,11 (input)
!**         KLEV:  NO. OF PRESSURE LEVELS OF THE RT-CODE (output)
!**         PLEVS: LIST OF PRESSURE LEVELS OF THE RT-CODE (output)

!**   EXTERNALS
!     ---------
!        RTTVI   - READ TOVS COEFFICIENTS (RT-CODE)

!     AUTHOR: TONY MCNALLY
!     DATE  : 91-11-30

!     MODIFICATIONS
!     -------------
!     Erik Andersson : 920304 - DOCTORize and multi-task.
!     Erik Andersson : 920818 - New version of RT-code
!     Erik Andersson : 921216 - Remove regression extrapolation
!     Erik Andersson : 930226 - Put regression extrapolation back as an option
!     Roger Saunders : 961021 - Modified call to RTTVI                         
!     Erik Andersson : 970220 - F90, simplify.

!     ------------------------------------------------------------------

      USE YOMDIMO  , ONLY : NLSAT
      USE YOMLUN   , ONLY : NULERR
      USE YOMTVRAD , ONLY : TMINRT   ,TMAXRT   ,QMINRT   ,NJPPF    ,
     &            EMIS     ,RCLAMT   ,RCLPRES  ,OZON

      IMPLICIT LOGICAL (L)


      REAL PLEVS(NLSAT)
      INTEGER KIDSAT(KNSAT)

!*     1.  Check number of levels

      IF(NLSAT.NE.40) THEN
        WRITE(NULERR,'('' RTSETUP: NLSAT.NE.40'',I6)') NLSAT
        CALL ABOR1('RTSETUP: NLSAT.NE.40  ')
      ENDIF

!*     2.  ASSIGN STATEMENTS

! -- NESDIS 40 levels
      PLEVS=(/10.,20.,50.,100.,150.,200.,300.,400.,500.,700.,
     & 1000.,1500.,2000.,2500.,3000.,5000.,6000.,7000.,8500.,10000.,
     & 11500.,13500.,15000.,20000.,25000.,30000.,35000.,
     & 40000.,43000.,47500.,
     & 50000.,57000.,62000.,67000.,70000.,78000.,85000.,92000.,
     & 95000.,100000./)

! -- Limits for the validity of the RT-regression
      TMAXRT=(/
     & 305.,301.,317.,323.,322.,322.,314.,302.,296.,292.,274.,268.,
     & 263.,261.,260.,258.,258.,257.,257.,256.,255.,254.,253.,255.,
     & 259.,264.,272.,279.,283.,288.,290.,296.,299.,304.,306.,312.,
     & 317.,320.,322.,350./)
      TMINRT=(/
     & 187.,200.,193.,178.,179.,179.,178.,178.,178.,176.,172.,172.,
     & 168.,168.,168.,170.,172.,173.,171.,168.,173.,175.,175.,182.,
     & 185.,187.,193.,195.,198.,202.,204.,209.,212.,215.,217.,220.,
     & 221.,217.,216.,150./)
      QMINRT(1:25)=-99.
      QMINRT(26:40)=(/-6.0,-6.0,-6.0,-6.0,-6.0
     &               ,-6.0,-4.3,-4.1,-4.0,-3.9
     &               ,-2.8,-2.5,-2.5,-2.5,-2.5/)

!*     3.  OPEN AND READ SATELLITE TRANSMITTANCE FILES

      IERR=0
      CALL RTTVI(IERR,KIDSAT,KNSAT,1,1,NJPPF)
      IF(IERR.NE.0) THEN
        WRITE(NULERR,'('' RTSETUP: RTTVI ERROR  '',I6)') IERR
        CALL ABOR1('RTSETUP: RTTVI ERROR  ')
      ENDIF

!*     4.  RETURN RT PRESSURE INFORMATION

      KLEV=NLSAT

!*     5.  SET UP CLOUD AND EMISSIVITY PARAMETERS

      EMIS    = 1.0
      RCLAMT  = 0.0
      RCLPRES = 500.0
      OZON    = 347.0

      RETURN
      END SUBROUTINE RTSETUP
