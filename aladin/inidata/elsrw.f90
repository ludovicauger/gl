      SUBROUTINE ELSRW(LDIFI)

!**** *ELSRW* - Control of time events for large scale fields

!     Purpose :   For some time steps: Swap ,
!     -------     read   in GT3BUF the large scale field
!                 Compute EWB1 and EWB2.

!** Interface :
!   ----------
!              *CALL* *ELSRW
!              Explicit arguments :   LDIFI: true if called from dfi session
!              -------------------
!              Implicit arguments :  None
!              -------------------
!     Method.
!     ------
!     Externals.
!     ---------
!            ERLBC : Read  and write into buffer for time NETLS2
!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN
!     Author.
!     ------
!        V. Ducrocq     *CNRM/GMAP*   METEO-FRANCE

!     Modifications.
!     -------------
!        Original : 92-04-24
!        95-02-14 : by R. Bubnova: read LBC forward
!        Modified : 96-05-22 V.I. & L.D.  clean coupling 
!ms      Modified : 97-05-?? M.Siroka, change EWB if LBIAS (extrapol. forward)
!        Modified : 97-05-09 D.Dvorak -> quadratic interpolation of LBC  
!        Modified : 97-06-23 G.Gregoric - merging  
!----------------------------------------------------------------------


      USE YOMCT0   , ONLY : NSTOP
      USE YOMCT2   , ONLY : NSTAR2
      USE YOMCT3   , ONLY : NSTEP
      USE YEMCT3   , ONLY : EWB1     ,EWB2     ,NETLS1   ,NETLS2   ,
     &            LESWLS
      USE YOMLUN   , ONLY : NEFLS
      USE YEMDYN   , ONLY : NEFRCL
      USE YOMINI   , ONLY : NEINI    ,LBIAS
      USE YOMDFI   , ONLY : NEDFI    ,NSTDFI
      USE YEMCT0   , ONLY : LQCPL

      IMPLICIT LOGICAL(L)

!----------------------------------------------------------------------
!*    1. Fist time step
!      ----------------

      IF (NSTEP.EQ.NSTAR2) THEN
        NETLS1=NSTEP
        NETLS2=NETLS1+NEFRCL
      ENDIF
!-----------------------------------------------------------------
!*    2. Swapping time step
!      ---------------------

      IF (NEINI.EQ.2.AND.NEDFI.EQ.6) THEN
        LLSWAP = (LDIFI.AND.(NSTEP.EQ.NETLS2).AND.(NSTEP.NE.NSTOP))
     &   .OR.((.NOT.LDIFI).AND.(NSTEP+NSTDFI.EQ.NETLS2).AND.
     &   (NSTEP.NE.NSTOP))
      ELSE
        LLSWAP=((NSTEP.EQ.NETLS2).AND.(NSTEP.NE.NSTOP))
      ENDIF

      IF (LLSWAP) THEN
        NETLS1=NETLS2
        NETLS2=NETLS1+NEFRCL
        IECLS=NEFLS+(NETLS2-NSTAR2)/NEFRCL
        LESWLS=.NOT.LESWLS
        IFILE = (NETLS2-NSTAR2)/NEFRCL + 1
        CALL ERLBC(IFILE)
      ENDIF
!-----------------------------------------------------------------
!*    3. Compute the weight EWB1 and EWB2
!        --------------------------------

      IF((NSTEP.EQ.NSTOP).AND.(NSTEP.EQ.NETLS2))THEN
        IF (LQCPL) THEN
          EWB2=REAL(NEFRCL)
          EWB1=EWB2**2
        ELSE    
          EWB1=0.
          EWB2=1.
        ENDIF 
      ELSE
        IF (LQCPL) THEN
          EWB2=REAL(NSTEP-NETLS1)
          EWB1=EWB2**2
        ELSEIF ( LBIAS ) THEN
!ms
          EWB1=REAL(NETLS2+NSTEP)/REAL(NEFRCL)
          EWB2=-REAL(NSTEP-NETLS1)/REAL(NEFRCL)
        ELSE    
          EWB1=REAL(NETLS2-NSTEP)/REAL(NEFRCL)
          EWB2=REAL(NSTEP-NETLS1)/REAL(NEFRCL)
        ENDIF 
        IF (.NOT.LDIFI.AND.NEINI.EQ.2.AND.NEDFI.EQ.6
     &        .AND..NOT.LBIAS) THEN
          IF (LQCPL) THEN
            EWB2=REAL(NSTEP+NSTDFI-NETLS1)
            EWB1=EWB2**2
          ELSE
            EWB1=REAL(NETLS2-1-(NSTEP+NSTDFI))/REAL(NEFRCL)
            EWB2=REAL((NSTEP+NSTDFI)-NETLS1+1)/REAL(NEFRCL)
          ENDIF
        ENDIF  
      ENDIF
      RETURN
      END SUBROUTINE ELSRW
