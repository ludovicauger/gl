      SUBROUTINE ESC2R(KTIMLEV,LDIO,IGL,KFIELDS,KPGA,KPROMA)


!**** *ESC2R* - Read in Large scale gridpoint array from I/O file or buffer

!     Purpose : Read in Large scale gridpoint array from I/O file or buffer
!     -------   Interpolate lineary in time, and put in "local to a task"
!                array  KPGA.

!** Interface :
!   ----------
!              *CALL* *ESC2R(....)
!              Explicit arguments :
!              -------------------
!                       KTIMLEV - 0 or 1 if called from time t0 or t1 resp.
!                       LDIO - .TRUE. if I/O Scheme         (input)
!                       IGL  - first y of packet            (input)
!                       KCST
!                       KBL
!                       KFIELDS - number of horizontal fields in KPGA (input)
!                       KPGA -  "local to a task" array (output)
!              Implicit arguments :  None
!              -------------------
!     Method.
!     ------
!     Externals. None
!     ---------
!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN
!     Author.
!     ------
!        V. Ducrocq  *CNRM/GMAP*  METEO-FRANCE

!     Modifications.
!     -------------
!        Original : 92-04-16
!          G. Radnoti: 94-01-14 including linear interpolation to time t1
!          V. Ivanovici: 94-06-23 corection of the wights for the backward
!                                 integration during DFI
!          Modified : 95-06-03  F90-LD
!          Modified : 96-06-11  L.D. ->AL06
!ms        Modified : 97-05-??  M.Siroka : incremental DFI for LELAM
!          Modified : 97-09-05  D.Dvorak -> quadratic interpolation of LBC
!----------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGSAG
      USE YEMCT3   , ONLY : EWB1     ,EWB2     ,LESWLS
      USE YOMCT0   , ONLY : NCONF
      USE YEMGT3B  , ONLY : NBZONLW  ,NBZONLE  ,NELOEN   ,NBZONC   ,
     &            NEDLST   ,GT3BUF
      USE YEMDYN   , ONLY : NEFRCL
      USE YOMDYN   , ONLY : TSTEP
      USE YOMINI   , ONLY : LBIAS
      USE YEMCT0   , ONLY : LQCPL

      IMPLICIT LOGICAL(L)

      REAL KPGA(KPROMA,KFIELDS)

!----------------------------------------------------------------------

!*     1. Initialize
!        -----------

      IGT3=0
      KPGA=0.
      KCST=0
      IROF=0

!----------------------------------------------------------------------

!*     2. Copy from gridpoint buffer
!        --------------------------


      IF ( NCONF.NE.701 ) THEN
        IF (LQCPL) THEN
          IF (KTIMLEV.EQ.0)THEN
            ZWB2=EWB2
          ELSE
            IF (TSTEP.GT.0.0) THEN
              ZWB2=EWB2+1
            ELSE
              ZWB2=EWB2-1
            ENDIF
          ENDIF
          ZWB1=ZWB2**2
        ELSE
          IF (KTIMLEV.EQ.0) THEN
            ZWB1=EWB1
            ZWB2=EWB2
          ELSE
!        *** KTIMLEV = 1 ***
            IF (TSTEP.GT.0.0) THEN
              ZINC=1./REAL(NEFRCL)
            ELSE
              ZINC=-1./REAL(NEFRCL)
            ENDIF
!ms
!ms  IF INCREMENTAL DFI => extrapolation forward => ZINC vice versa
!ms
            IF (LBIAS) ZINC=-1.*ZINC
!ms
            ZWB1=EWB1-ZINC
            ZWB2=EWB2+ZINC
          ENDIF
        ENDIF 
      ENDIF

      IGT3=0
      DO JGL=NDGSAG,IGL-1
        DO I=1,NBZONLW(JGL)
          IGT3=IGT3+1
        ENDDO
        DO I=1,NBZONLE(JGL)
          IGT3=IGT3+1
        ENDDO
        DO I=1,NELOEN(JGL)
          IGT3=IGT3+1
        ENDDO
      ENDDO
      IGT3=IGT3*KFIELDS

      IF (.NOT.LDIO) THEN
        IF (LQCPL) THEN
          ISTART =NEDLST*KFIELDS
        ELSE
          IF (LESWLS) THEN
            ISTART1=NEDLST*KFIELDS
            ISTART2=0
          ELSE
            ISTART2=NEDLST*KFIELDS
            ISTART1=0
          ENDIF
        ENDIF

        DO JFLD=1,KFIELDS
          DO I=1,NBZONLW(IGL)
            IGT3=IGT3+1
            IROF=IROF+1
            IF ( NCONF.EQ.701 ) THEN
              KPGA(IROF,JFLD)=GT3BUF(ISTART2+KCST+IGT3)
            ELSE
              if (lQCPL) THEN
                KPGA(IROF,JFLD)=ZWB1*GT3BUF(ISTART+KCST+IGT3)
     &           +ZWB2*GT3BUF(2*ISTART+KCST+IGT3)+GT3BUF(KCST+IGT3)
              ELSE
                KPGA(IROF,JFLD)=ZWB1*GT3BUF(ISTART1+KCST+IGT3)+
     &           ZWB2*GT3BUF(ISTART2+KCST+IGT3)
              ENDIF
            ENDIF
          ENDDO
          DO I=1,NBZONC(IGL)
            IROF=IROF+1
            KPGA(IROF,JFLD)=0.
          ENDDO
          DO I=1,NBZONLE(IGL)
            IGT3=IGT3+1
            IROF=IROF+1
            IF ( NCONF.EQ.701 ) THEN
              KPGA(IROF,JFLD)=GT3BUF(ISTART2+KCST+IGT3)
            ELSE
              IF (LQCPL) THEN
                KPGA(IROF,JFLD)=ZWB1*GT3BUF(ISTART+KCST+IGT3)
     &           +ZWB2*GT3BUF(2*ISTART+KCST+IGT3)+GT3BUF(KCST+IGT3)
              ELSE
                KPGA(IROF,JFLD)=ZWB1*GT3BUF(ISTART1+KCST+IGT3)+
     &           ZWB2*GT3BUF(ISTART2+KCST+IGT3)
              ENDIF
            ENDIF
          ENDDO 
          DO I=1,NELOEN(IGL)
            IGT3=IGT3+1
            IROF=IROF+1
            IF ( NCONF.EQ.701 ) THEN 
              KPGA(IROF,JFLD)=GT3BUF(ISTART2+KCST+IGT3)
            ELSE
              IF (LQCPL) THEN
                KPGA(IROF,JFLD)=ZWB1*GT3BUF(ISTART+KCST+IGT3)
     &           +ZWB2*GT3BUF(2*ISTART+KCST+IGT3)+GT3BUF(KCST+IGT3)
              ELSE
                KPGA(IROF,JFLD)=ZWB1*GT3BUF(ISTART1+KCST+IGT3)+
     &           ZWB2*GT3BUF(ISTART2+KCST+IGT3)
              ENDIF
            ENDIF
          ENDDO
          IROF=0
        ENDDO
        KCST=IGT3
      ELSE

      ENDIF

      RETURN
      END SUBROUTINE ESC2R
