      SUBROUTINE WVCOUPLE(PSTEP,KSTPW,LDSTOP,LDWRRE)

!**** *WCOUPLE* - CALLS THE WAVE MODEL TO OBTAIN THE 
!                 CHARNOCK "CONSTANT" FIELD

!     P. VITERBO               E.C.M.W.F.      06/09/88
!     P. VITERBO               E.C.M.W.F.       3/02/92
!     P. VITERBO AND J. DOYLE  E.C.M.W.F.      13/06/96
!     J. DOYLE                 E.C.M.W.F.      08/11/96

!        (CY15R2 VERSION)

!                            1.  U/V AT NLEV ENCODED
!                            2.  U/V (GRIB) PASSED from ATM to WAVE
!                            3.  BETA (LAT/LON WAVE) PASSED FROM WAVE TO ATM
!                            4.  BETA interpolated from (LAT/LON WAVE) to RG
!                            5.  BETA loaded in memory as extra-field 

!        (CY16R1 VERSION)

!     B. HANSEN                E.C.M.W.F.      01/04/97
!                        6.  Restart and Stop signals passed through.

!        (CY18R3 VERSION)
!     J. BIDLOT                E.C.M.W.F.      07/01/98
!                            7. deallocate unused wave model arrays

!     PURPOSE.
!     --------

!           THIS ROUTINE CALLS THE WAVE MODEL TO OBTAIN THE CONTRIBUTION
!     OF THE LONG WAVES TO THE TOTAL STRESS. THE INFORMATION IS CARRIED
!     THROUGH AN EQUIVALENT CHARNOCK "CONSTANT" FIELD

!     INTERFACE.
!     ----------

!           *CALL* *WVCOUPLE(LDSTOP,LDWRRE)*.

!           *WVCOUPLE* IS CALLED FROM *CNT4*.

!           *WVCOUPLE* HAS FOUR INPUT PARAMETERS.

!          LDSTOP* - SET .TRUE. IF STOP SIGNAL RECEIVED.
!          LDWRRE* - SET .TRUE. IF RESTART FILE SIGNAL RECEIVED.
!          PSTEP*  - LENGTH OF THE IFS TIMESTEP IN SECONDS.
!          KSTPW*  - FREQUENCY OF CALL TO THE WAVE MODEL.


!    METHOD.
!     -------

!           FIRST THE CHARNOCK FIELD IS OBTAINED IN A REGULAR LAT/LON
!     GRID, WITH THE LATITUDE POINTS BETWEEN *PPSOUTW AND *PPNORTW. THE
!     ARRAY IS THEN EXTENDED TO COVER THE WHOLE GLOBE AND A CONVERSION
!     TO GAUSSIAN GRID IS MADE. THE FINAL CHARNOCK FIELD IS KEPT
!     CONSTANT UNTIL THE NEXT TIME THE POSTPROCESSING IS CALLED.

!        BRIEFLY, THE LOWEST MODEL LEVEL WINDS AS GLOBAL ARRAYS HAVE
!      BEEN CREATED IN *CALLPAR*
!        THE WAVEMODEL IS CALLED IN THIS ROUTINE, AND THIS WINDS ARE
!     USED AS FORCING CONDITIONS FOR OBTAINING THE WAVE STATE, FROM
!     WHICH THE LONGWAVE CONTRIBUTION TO THE STRESSES IS DERIVED IN THE
!     FORM OF A MODIFIED CHARNOCK CONSTANT AND PASSED TO THE ATMOSPHERIC
!     MODEL AS AN ARRAY IN THE WAVEMODEL GRID (SCANNED SOUTH TO NORTH)
!                   *ZBETAWN*      (NLONW,NLATW).
!     AN INTERPOLATION IS PERFORMED AND THE CORRESPONDING VALUES IN THE
!     ATMOSPHERIC GRID ARE OBTAINED AS AN ATM GRID ARRAY
!     UNTIL THE NEXT TIME THE WAVEMODEL IS CALLED, *VDIFF*
!     WILL CALCULATE THE ROUGHNESS LENGTH OVER THE OCEANS BY USING
!     THIS MODIFIED CHARNOCK CONSTANT IN THE CHARNOCK EQUATION AND
!     *VDFUPDZ0* WILL USE THIS ROUGHNESS LENGTH.


!     EXTERNALS.
!     ----------

!          *WVCOUPLE* CALLS:

!             *WAVEMDL*  - TO RUN THE WAVE MODEL PRODUCING THE STRESSES.
!             *WVWG2RG*  - TO CONVERT FIELDS COMING FROM THE WAVE MODEL
!                          FROM REGULAR GRID TO GAUSSIAN GRID.

!     REFERENCES.
!     -----------

!           NONE.

!  ADD EXTRA FIELDS CODE TO COMMON BLOCK, CHANGE CALLPAR AND THIS 
!  ROUTINE

!  3 FLAVOURS FOR ZBETA, LABELLED ZBETAXX, WHERE XX STANDS FOR

!          WN  - NON-EXTENDED WAVE MODEL GRID
!          WX  - POLE-EXTENDED WAVE MODEL GRID
!          RG  - ATM REDUCED GAUSSIAN GRID


      USE YOMCT0   , ONLY : LFDBOP   ,LMESSP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDIM   , ONLY : NDGL     ,NDLON
      USE YOMLUN   , ONLY : NULOUT
      USE YOEWCOU  , ONLY : NLONW    ,NLATW    ,NLON1W   ,NLAT1W   ,
     &            NNORXW   ,NDURAT   ,LWCOU    ,LWCOU2W  ,CBEGDAT
      USE YOEVDF   , ONLY : RCHAR

      IMPLICIT LOGICAL(L)

! temporary
! temporary

      CHARACTER *6 CLBETA
      DATA CLBETA / 'beta  ' /

      INTEGER IUGB(NDLON*NDGL),IVGB(NDLON*NDGL)
      REAL ZBETARG(NDLON*NDGL)  , ZBETAWN(NLONW,NLATW),
     &     ZBETAWX(NLON1W,NLAT1W), ZDELLO(NLATW), ZDXNS(NLAT1W)

      DATA LLFRST/.TRUE./

!     ------------------------------------------------------------------
      
      IF (NSTEP.GT.0 .AND. LWCOU) THEN
        WRITE(NULOUT,*) '------------------------------------',
     &                  '----------------------------------- '      
        WRITE(NULOUT,*) 'THE WAVE MODEL IS CALLED FOR '      
        IF (LWCOU2W) THEN
          WRITE(NULOUT,*) 'TWO-WAY INTERACTION BETWEEN WIND AND WAVES '
        ELSE
          WRITE(NULOUT,*) 'ONE-WAY INTERACTION BETWEEN WIND AND WAVES '
        ENDIF
        WRITE(NULOUT,*) ' '      
      ENDIF

      IF (NSTEP.EQ.0 .OR. .NOT.LWCOU) RETURN

!*       1.    GRIB CODING OF LOW LEVEL WINDS.
!              ---- ------ -- --- ----- ------

      CALL WVXF2GB(IUGB,IVGB,ILEN)


!*       2.    ALLOCATE WAVE RELATED ARRAYS.
!              -------- ---- ------- -------

      CALL WVALLOC(LFDBOP,LMESSP,LWCOU,LWCOU2W)

!     ------------------------------------------------------------------

!*       3.    CALLS THE WAVE MODEL.
!              ----- --- ---- ------

      DO JLA=1,NLATW
        DO JLO=1,NLONW
          ZBETAWN(JLO,JLA)=0.
        ENDDO
      ENDDO

      IDURAT=NDURAT
      IDELWI=NINT(PSTEP)*KSTPW

      CALL WAVEMDL (CBEGDAT, IDELWI, IDURAT, IUGB, IVGB, ILEN, ZBETAWN,
     &              NLONW, NLATW, LDSTOP, LDWRRE, LLRESTARTED, ZDELLO)

      IF (LLFRST) THEN
        LLFRST=.FALSE.
        IF (LLRESTARTED) THEN
          WRITE (NULOUT,*)
     &    'WVCOUPLE: WAM RESTARTED FOR DATE = ', CBEGDAT
        ENDIF
      ENDIF
      IF ( LDSTOP.OR. LDWRRE) THEN
        WRITE (NULOUT,*)
     &    'WVCOUPLE: WAM CREATED RESTART FILES '
      ENDIF

!     ------------------------------------------------------------------
!*        5.   DEALLOCATE UNUSED ARRAYS
!              ---------- ------ ------

      CALL WVDEALLOC

!     ------------------------------------------------------------------

!*        6.    OBTAINS THE WAVE STRESSES IN THE REDUCED GRID.
!               ------- --- ---- -------- -- --- ------- -----

      IF (LWCOU2W) THEN

!         5.1   EXTENDS THE LAT/LON STRESSES TO THE POLAR AREAS.

        DO JLA=1,NLAT1W
          DO JLO=1,NLON1W
            ZBETAWX(JLO,JLA)=RCHAR
          ENDDO
        ENDDO

        DO JLA=1,NLATW
          DO JLO=1,NLON1W
            ZBETAWX(JLO,JLA+NNORXW)=ZBETAWN(JLO,JLA)
          ENDDO
        ENDDO

        DO JLA=1,NNORXW
            ZDXNS(JLA)=ZDELLO(1)
        ENDDO
        DO JLA=NNORXW+1,NLATW+NNORXW
            ZDXNS(JLA)=ZDELLO(JLA-NNORXW)
        ENDDO
        DO JLA=NLATW+NNORXW+1,NLAT1W
            ZDXNS(JLA)=ZDELLO(NLATW)
        ENDDO

!        5.2   CONVERTS FROM REGULAR LAT/LON USED BY THE WAVE MODEL
!              INTO THE REDUCED GRID OF THE ATMOSPHERIC MODEL.

        CALL WVWG2RG(ZBETAWX,NLON1W,NLAT1W,ZDXNS, 
     &               ZBETARG,IRG,NDGL,NDLON*NDGL)

!     ------------------------------------------------------------------

!*       6.    PUT THE CHARNOCK FIELD IN THE SURFACE WORK FILE
!              --- --- -------- ----- -- --- ------- ---- ----

        CALL WVRG2XF(ZBETARG,IRG)

      ENDIF

      IF (NSTEP.GT.0 .AND. LWCOU) THEN
        WRITE(NULOUT,*) ' '      
        WRITE(NULOUT,*) 'END OF WAVE MODEL CALL '      
        WRITE(NULOUT,*) '------------------------------------',
     &                  '----------------------------------- '      
      ENDIF


      RETURN
      END SUBROUTINE WVCOUPLE
