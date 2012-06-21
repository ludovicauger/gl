      SUBROUTINE O3CHEM ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KVCLIS,
! - INPUT  2D .
     &                   PAPRS,PAPRSF,PDELP,PKOZO,POZONE,PT,
! - UPDATE 2D .
     &                   PTENO3,
! - OUTPUT 2D .
     &                   PFCHO3)


!**** *O3CHEM* PHOTOCHEMICAL FLUX AND TENDENCY

!     PURPOSE.
!     -------
!     - CALCULATION OF OZONE FLUX AND TENDENCY
!       DUE TO PHOTOCHEMICAL SOURCES AND SINKS
!       (MIXING RATIO RELATIVE TO MASS)

!**   Interface.
!     ----------
!        *CALL* *O3CHEM*

!-----------------------------------------------------------------------

! -   INPUT ARGUMENTS.
!     -------------------

! - DIMENSIONS ETC.

!       KIDIA     : START OF HORIZONTAL LOOP
!       KFDIA     : START OF HORIZONTAL LOOP
!       KLON      : HORIZONTAL DIMENSION
!       KTDIA     : START OF THE VERTICAL LOOP IN THE PHYSICS
!                   (IF SOME LEVELS ARE SKIPPED AT THE TOP OF THE MODEL).
!       KLEV      : END OF VERTICAL LOOP AND VERTICAL DIMENSION
!       KVCLIS    : NUMBER OF PHOTOCHEMICAL COEFFICIENTS



! - 2D (0:KLEV) .

!       PAPRS     : PRESSURE ON HALF-LEVELS.

! - 2D (1:KLEV) .

!       PAPRSF    : PRESSURE ON FULL LEVELS. 
!       PDELP     : LAYER THICKNESS IN PRESSURE UNITS.
!       PKOZO     : PHOTOCHEMICAL COEFFICIENTS COMPUTED FROM A
!                   2D PHOTOCHEMICAL MODEL (KVCLIS=7)

!       POZONE    : MASS MIXING RATIO OF OZONE
!       PT        : TEMPERATURE


! -   UPDATED ARGUMENTS.
!     -----------------
! - 2D (1:KLEV) TENDENCY .
!       PTENO3     :  PHOTOCHEMICAL TENDENCY FOR OZONE


! -   OUTPUT ARGUMENTS.
!     -----------------

! - 2D (0:KLEV) FLUX . 
!       PFCHO3     :  PHOTOCHEMICAL FLUX FOR OZONE

!-----------------------------------------------------------------------

!     Externals.
!     ---------

!     Method.
!     -------

!      D(POZONE) / DT = PKOZO2 + PKOZO3 * ( POZONE - PKOZO1 )
!                              + PKOZO5 * ( PT     - PKOZO4 )
!                              + PKOZO7 * (PZCOLO3 - PKOZO6 )


!     Reference.
!    -----------
!         CARIOLLE ET DEQUE, JGR,91,10.825,1986

!     Author
!    --------
!         96-12-05, A. Untch (based on ACOZONE by A. Lasserre-Bigorry)

!     Modifications :
!    ----------------

!-----------------------------------------------------------------------


      USE YOMCST   , ONLY : RG
      USE YOMPHY2  , ONLY : TSPHY


      REAL POZONE(KLON,KLEV),PAPRS(KLON,0:KLEV),PAPRSF(KLON,KLEV)
     &    ,PT(KLON,KLEV),PDELP(KLON,KLEV)
     &    ,PFCHO3(KLON,0:KLEV),PKOZO(KLON,KLEV,KVCLIS)
     &    ,PTENO3(KLON,KLEV)
      REAL ZCOLO3(KLON,KLEV),ZANEX(KLON,KLEV)
     &    ,ZDELPS(KLON,KLEV)

!*
!     ------------------------------------------------------------------

!         PRELIMINARY COMPUTATIONS AND VARIOUS INITIALIZATIONS


      ZGDT=RG*TSPHY
      ZGDTI=1./ZGDT

      ZEPS=1.E-11

!    COMPUTATION OF UPPER HALF-LAYER DEPTH FOR THE WHOLE ATMOSPHERIC COLUMN

!       ZDELPS   : UPPER HALF-LAYER DEPTH

      DO JLEV=1,KLEV
        DO JLON=KIDIA,KFDIA
          ZDELPS(JLON,JLEV)=PAPRSF(JLON,JLEV)-PAPRS (JLON,JLEV-1)
        ENDDO
      ENDDO

!    INITIALIZATION TO ZERO

      PFCHO3(:,:)=0.
      ZCOLO3(:,1)=0.

!*   COMPUTATION OF MIXING RATIO AT TIME T+DT


      DO JLEV=KTDIA,KLEV
        DO JLON=KIDIA,KFDIA
          ZANEX(JLON,JLEV)=( PKOZO(JLON,JLEV,2)
     &  + PKOZO(JLON,JLEV,5)*(PT(JLON,JLEV)-PKOZO(JLON,JLEV,4))
     &  + PKOZO(JLON,JLEV,7)*(ZCOLO3(JLON,JLEV)-PKOZO(JLON,JLEV,6))
     &  - PKOZO(JLON,JLEV,1)*PKOZO(JLON,JLEV,3) )*TSPHY
     &  + POZONE(JLON,JLEV)
          ZRAPP=1.-TSPHY*( PKOZO(JLON,JLEV,3)
     &     + PKOZO(JLON,JLEV,7)*ZDELPS(JLON,JLEV)/RG )
          ZANEX(JLON,JLEV)=ZANEX(JLON,JLEV)/ZRAPP
          IF(JLEV.LT.KLEV) ZCOLO3(JLON,JLEV+1)=ZCOLO3(JLON,JLEV)
     &     +PDELP(JLON,JLEV)*MAX(ZEPS,ZANEX(JLON,JLEV))/RG
        ENDDO
      ENDDO

!*   COMPUTATION OF THE ACTUAL TREND DIVIDED BY RG

      DO JLEV=KTDIA,KLEV
        DO JLON=KIDIA,KFDIA
          ZANEX(JLON,JLEV)=ZGDTI*(ZANEX(JLON,JLEV)-POZONE(JLON,JLEV))
!    UPDATE OZONE TENDENCY            
          PTENO3(JLON,JLEV)=PTENO3(JLON,JLEV)+ZANEX(JLON,JLEV)
        ENDDO
      ENDDO

!   THE FLUX IS CALCULATED BY VERTICAL INTEGRATION (FROM THE TOP) OF
!   THE TREND. THE FLUX IS ASSUMED TO BE ZERO AT THE FIRST LEVEL (KTDIA)


      DO JLEV=KTDIA,KLEV
        DO JLON=KIDIA,KFDIA
          PFCHO3(JLON,JLEV)=PFCHO3(JLON,JLEV-1)
     &           - ZANEX(JLON,JLEV)*PDELP(JLON,JLEV)
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE O3CHEM
