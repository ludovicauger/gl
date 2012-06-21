      SUBROUTINE COSJG

!**** *COSJG*    - Controls JG term computation.

!     PURPOSE.
!     --------

!        Manage data flow and control of JG

!**   INTERFACE.
!     ----------

!        *CALL* *COSJG*

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!           STEPO,SWAP53,CVAR2,COSTRAJG,CVARAD,ADD5TO3

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        J.N.THEPAUT AND P.COURTIER   *ECMWF*
!        BASED ON W. HECKLEY'S CODE (Jg in previous SIM4D)

!     MODIFICATIONS.
!     --------------

!        W. HECKLEY 91:10:10 - EFFICIENCY OF NCNTVAR=2
!                              See also *SIM4D*
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        Modified 95-10-30 by M.Hamrud  : removed CLCONF
!        Modified 96-04-04 by L.Isaksen : Adapted for Message Passing
!        Modified 97-05    by G. Gregoric and S. Issara: ALADIN 3DVAR


      USE YOMDIM   , ONLY : NFLEVL   ,NSPEC2
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NSTART   ,NCNTVAR  ,LELAM
      USE YOMCT3   , ONLY : NSTEP    ,NSPLI
      USE YOMCVA   , ONLY : NVADIM
      USE YOMNMIA  , ONLY : NITNMI   ,LNMIRQ   ,LNPROJ
      USE YOMJG    , ONLY : LJGBAL   ,LNOQ
      USE YOMSP    , ONLY : SPQPRIME ,SPQ
      USE YOMVAR   , ONLY : LJC
      USE YOMVRTL  , ONLY : L131TL
      USE YOMCAIN  , ONLY : CAIN     ,CAININ
      USE YEMECAIN , ONLY : ECAIN    ,ECAININ

      IMPLICIT LOGICAL (L)
      REAL ZRVOR(NFLEVL,NSPEC2),ZRDIV(NFLEVL,NSPEC2)
      REAL ZRT(NFLEVL,NSPEC2)
      REAL ZGVOR(NFLEVL,NSPEC2),ZGDIV(NFLEVL,NSPEC2)
      REAL ZGT(NFLEVL,NSPEC2)
      REAL ZVAZX(NVADIM)

!     ------------------------------------------------------------------

!*    1.    PRINT.
!           ------

      WRITE(UNIT=NULOUT,FMT='('' START JG COMPUTATIONS '')')
!     ------------------------------------------------------------------

!*    2.    Read trajectory.
!           ----------------

      ISTEP = NSTEP
      ISPLI = NSPLI
      IF (NCNTVAR.EQ.2 .AND. .NOT.(LNMIRQ .OR. LNPROJ .OR. LJGBAL)) THEN
        NSTEP = NSTART - NITNMI
        NSPLI = 1
      ENDIF
      CALL STEPO('B00000000')
      NSTEP = ISTEP
      NSPLI = ISPLI
      IF(L131TL) THEN

!*    building of Xb + dX in SP5 before swaping.

!     save gradient of Jo locally.
        IF (LELAM) THEN
          CALL ECAININ(ZVAZX)
        ELSE 
          CALL CAININ(ZVAZX)
        ENDIF
!     read dX in SP3
        CALL STEPO('J00000000')
!     add Xb + dX in SP5
        CALL ADD3TO5         
!     restore grad Jo in SP3
        IF (LELAM) THEN
          CALL ECAIN(ZVAZX)
        ELSE 
          CALL CAIN(ZVAZX)
        ENDIF
      ENDIF


!     ------------------------------------------------------------------

!*    3.    Store Jo gradient in SP5 and read X or X' into SP3
!           --------------------------------------------------

      CALL SWAP53

!     ------------------------------------------------------------------

!*    4.    Computes (X-Xg)/SIGMAg.
!           -----------------------

      IF (NCNTVAR.EQ.2) THEN
        LNOQ=.TRUE.
      ENDIF

      IF (LJGBAL) THEN
        CALL CVARBL(ZRVOR,ZRDIV,ZRT,ZGVOR,ZGDIV,ZGT)
      ELSEIF (NCNTVAR.NE.2 .OR. LNMIRQ .OR. LNPROJ) THEN
        CALL CVAR2
      ELSE
!        DO NOTHING - SP3 contains (X-Xg)/sigma
      ENDIF

      LNOQ=.FALSE.

      IF (NCNTVAR.EQ.2 .AND. (LNMIRQ .OR. LNPROJ .OR. LJGBAL)) THEN
        DO JLEV=1,NFLEVL
          DO JNM=1,NSPEC2
            SPQ(JLEV,JNM)=SPQPRIME(JLEV,JNM)
          ENDDO
        ENDDO    
      ENDIF

!     ------------------------------------------------------------------

!*    5.    Evaluate Jg and its gradient.
!           -----------------------------

      IF (LELAM) THEN
        CALL ECOSTRAJG(ZRVOR,ZRDIV,ZRT,ZGVOR,ZGDIV,ZGT)
      ELSE
        CALL COSTRAJG(ZRVOR,ZRDIV,ZRT,ZGVOR,ZGDIV,ZGT)
      ENDIF

!     ------------------------------------------------------------------

!*    6.    Adjoint of CVAR2.
!           ----------------

      IF (NCNTVAR.EQ.2) THEN
        LNOQ=.TRUE.
      ENDIF  

      IF (LJGBAL) THEN
        CALL CVARBLAD(ZRVOR,ZRDIV,ZRT,ZGVOR,ZGDIV,ZGT)
      ELSEIF (NCNTVAR.NE.2 .OR. LNMIRQ .OR. LNPROJ) THEN
        CALL CVAR2AD
      ELSE
!        DO NOTHING - SP3 contains required gradient
      ENDIF

      LNOQ=.FALSE.

!     ------------------------------------------------------------------

!*    7.    Combines the gradients.
!           -----------------------

      IF (NCNTVAR.EQ.2) THEN
        IF (.NOT.(LNMIRQ.OR.LNPROJ.OR.LJGBAL)) THEN
!        Save Jg gradient and read gradient of Jo from SP5 into SP3
          IF (LJC) THEN
            ISTEP = NSTEP
            ISPLI = NSPLI
            NSTEP = NSTART - NITNMI
            NSPLI = 1
            CALL STEPO('T00000000')
            NSPLI = ISPLI
            NSTEP = ISTEP
          ENDIF
          CALL SWAP53
        ELSE
!        Swop Jg q gradient with Jo q gradient (SP5 and SP3)
!        Add Jo gradient from SP5 to Jg gradient in SP3, mass/wind only
          IF (LNMIRQ .OR. LJC) THEN
            DO JLEV=1,NFLEVL
              DO JNM=1,NSPEC2
                SPQPRIME(JLEV,JNM)=SPQ(JLEV,JNM)
              ENDDO
            ENDDO    
          ENDIF
          CALL SWAP53Q
          LNOQ = .TRUE.
          CALL ADD5TO3
          LNOQ = .FALSE.
        ENDIF
      ELSE
!       Add Jo gradient from SP5 to Jg gradient in SP3
        CALL ADD5TO3
      ENDIF
!     ------------------------------------------------------------------

!*    8.    PRINT.
!           ------

      WRITE(UNIT=NULOUT,FMT='('' END JG COMPUTATIONS '')')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE COSJG
