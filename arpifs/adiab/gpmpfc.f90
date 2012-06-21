      SUBROUTINE GPMPFC(KSTART,KPROF,KFLAG,PGM,
     & PUT0,PVT0,PDIVT0,PTT0L,PTT0M,PSPD0L,PSPD0M,PSVD0L,PSVD0M,
     & PUT9,PVT9,PDIVT9,PTT9L,PTT9M,PSPD9L,PSPD9M,PSVD9L,PSVD9M,
     & PUT0L,PVT0L,PVORT0,PQT0L,PQT0M,PO3T0L,PO3T0M,PLT0L,PLT0M,
     & PIT0L,PIT0M,PSVT0L,PSVT0M,
     & PVORT9,PUT9L,PVT9L)

!**** *GPMPFC* - Apply map factor

!     Purpose.
!     --------
!           Multiply or divide by map factor.

!**   Interface.
!     ----------
!        *CALL* *GPTF1(...)

!        Explicit arguments :
!        --------------------
!                              KSTART -  start of work
!                              KPROF  -  depth of work
!                              KFLAG  -         0 -> multiply, 1-> divide
!                              PGM    - map factor
!                              P.T0   - timestep t
!                              P.T9   - timestep t-dt

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!      Original : 94-01-18
!      Modified 95-02-06 by C. Temperton: two-time-level scheme
!      Modified 98-01-07 by E. Holm     : spectral ozone
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NPROMA   ,LVOR     ,
     &            LGRAQ    ,LUVDER   ,LSPO3    ,LSPL     ,LSPI
      USE YOMCT0   , ONLY : LTWOTL   ,LNHDYN   ,LVSLWBC

      IMPLICIT LOGICAL(L)

      REAL PGM   (NPROMA)
      REAL PUT0  (NPROMA,NFLEVG),PUT9  (NPROMA,NFLEVG)
      REAL PVT0  (NPROMA,NFLEVG),PVT9  (NPROMA,NFLEVG)
      REAL PDIVT0(NPROMA,NFLEVG),PDIVT9(NPROMA,NFLEVG)
      REAL PTT0L (NPROMA,NFLEVG),PTT9L (NPROMA,NFLEVG)
      REAL PTT0M (NPROMA,NFLEVG),PTT9M (NPROMA,NFLEVG)
      REAL PVORT0(NPROMA,NFLEVG),PVORT9(NPROMA,NFLEVG)
      REAL PUT0L (NPROMA,NFLEVG),PUT9L (NPROMA,NFLEVG)
      REAL PVT0L (NPROMA,NFLEVG),PVT9L (NPROMA,NFLEVG)
      REAL PQT0L (NPROMA,NFLEVG),PQT0M (NPROMA,NFLEVG)
      REAL PO3T0L(NPROMA,NFLEVG),PO3T0M(NPROMA,NFLEVG)
      REAL PLT0L (NPROMA,NFLEVG),PLT0M (NPROMA,NFLEVG)
      REAL PIT0L (NPROMA,NFLEVG),PIT0M (NPROMA,NFLEVG)
      REAL PSPD0L(NPROMA,NFLEVG),PSPD9L(NPROMA,NFLEVG)
      REAL PSVD0L(NPROMA,NFLEVG),PSVD9L(NPROMA,NFLEVG)
      REAL PSPD0M(NPROMA,NFLEVG),PSPD9M(NPROMA,NFLEVG)
      REAL PSVD0M(NPROMA,NFLEVG),PSVD9M(NPROMA,NFLEVG)
      REAL PSVT0L(NPROMA,NFLEVG,NFPASS),PSVT0M(NPROMA,NFLEVG,NFPASS)
      REAL ZGM   (NPROMA)
!     ------------------------------------------------------------------

!*       1. APPLY MAP FACTOR.
!           -----------------

      IF(KFLAG.EQ.0) THEN
        DO JROF=KSTART,KPROF   
          ZGM(JROF) = PGM(JROF)
        ENDDO
      ELSEIF(KFLAG.EQ.1) THEN
        DO JROF=KSTART,KPROF   
          ZGM(JROF) = 1./PGM(JROF)
        ENDDO
      ELSE
        CALL ABOR1('GPMPFC: ILLEGAL KFLAG')    
      ENDIF   
      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          PUT0  (JROF,JLEV) = PUT0  (JROF,JLEV)      * ZGM(JROF)
          PUT9  (JROF,JLEV) = PUT9  (JROF,JLEV)      * ZGM(JROF)
          PVT0  (JROF,JLEV) = PVT0  (JROF,JLEV)      * ZGM(JROF)
          PVT9  (JROF,JLEV) = PVT9  (JROF,JLEV)      * ZGM(JROF)
          PDIVT0(JROF,JLEV) = PDIVT0(JROF,JLEV)      *(ZGM(JROF)**2)
          PTT0L (JROF,JLEV) = PTT0L (JROF,JLEV)      * ZGM(JROF)
          PTT0M (JROF,JLEV) = PTT0M (JROF,JLEV)      * ZGM(JROF)
          IF (.NOT.LTWOTL) THEN
            PDIVT9(JROF,JLEV) = PDIVT9(JROF,JLEV)   *(ZGM(JROF)**2)
            PTT9L (JROF,JLEV) = PTT9L (JROF,JLEV)   * ZGM(JROF)
            PTT9M (JROF,JLEV) = PTT9M (JROF,JLEV)   * ZGM(JROF)
          ENDIF
          IF(LUVDER) THEN
            PUT0L (JROF,JLEV) = PUT0L (JROF,JLEV)   *(ZGM(JROF)**2)
            PVT0L (JROF,JLEV) = PVT0L (JROF,JLEV)   *(ZGM(JROF)**2)
            IF ((.NOT.LTWOTL).AND.LVSLWBC) THEN
              PUT9L(JROF,JLEV) = PUT9L(JROF,JLEV)   *(ZGM(JROF)**2)
              PVT9L(JROF,JLEV) = PVT9L(JROF,JLEV)   *(ZGM(JROF)**2)
            ENDIF
          ENDIF
          IF(LVOR) THEN
            PVORT0(JROF,JLEV) = PVORT0(JROF,JLEV)   *(ZGM(JROF)**2)
            IF ((.NOT.LTWOTL).AND.LVSLWBC) THEN
              PVORT9(JROF,JLEV) = PVORT9(JROF,JLEV) *(ZGM(JROF)**2)
            ENDIF
          ENDIF
          IF(LGRAQ) THEN
            PQT0L (JROF,JLEV) = PQT0L (JROF,JLEV)   * ZGM(JROF)
            PQT0M (JROF,JLEV) = PQT0M (JROF,JLEV)   * ZGM(JROF)
          ENDIF
          IF(LSPO3) THEN
            PO3T0L(JROF,JLEV) = PO3T0L(JROF,JLEV)   * ZGM(JROF)
            PO3T0M(JROF,JLEV) = PO3T0M(JROF,JLEV)   * ZGM(JROF)
          ENDIF
          IF(LSPL.AND.LGRAQ) THEN
            PLT0L (JROF,JLEV) = PLT0L (JROF,JLEV)   * ZGM(JROF)
            PLT0M (JROF,JLEV) = PLT0M (JROF,JLEV)   * ZGM(JROF)
          ENDIF
          IF(LSPI.AND.LGRAQ) THEN
            PIT0L (JROF,JLEV) = PIT0L (JROF,JLEV)   * ZGM(JROF)
            PIT0M (JROF,JLEV) = PIT0M (JROF,JLEV)   * ZGM(JROF)
          ENDIF
          IF(LNHDYN) THEN
            PSPD0L(JROF,JLEV) = PSPD0L(JROF,JLEV)   * ZGM(JROF)
            PSVD0L(JROF,JLEV) = PSVD0L(JROF,JLEV)   * ZGM(JROF)
            PSPD0M(JROF,JLEV) = PSPD0M(JROF,JLEV)   * ZGM(JROF)
            PSVD0M(JROF,JLEV) = PSVD0M(JROF,JLEV)   * ZGM(JROF)
            IF (.NOT.LTWOTL) THEN
              PSPD9L(JROF,JLEV) = PSPD9L(JROF,JLEV) * ZGM(JROF)
              PSPD9M(JROF,JLEV) = PSPD9M(JROF,JLEV) * ZGM(JROF)
              PSVD9L(JROF,JLEV) = PSVD9L(JROF,JLEV) * ZGM(JROF)
              PSVD9M(JROF,JLEV) = PSVD9M(JROF,JLEV) * ZGM(JROF)
            ENDIF
          ENDIF
        ENDDO
      ENDDO 

      DO JVAR=1,NFPASS
        DO JLEV=1,NFLEVG
          DO JROF=KSTART,KPROF

            PSVT0L(JROF,JLEV,JVAR) = PSVT0L(JROF,JLEV,JVAR) * ZGM(JROF)
            PSVT0M(JROF,JLEV,JVAR) = PSVT0M(JROF,JLEV,JVAR) * ZGM(JROF)

          ENDDO
        ENDDO
      ENDDO   

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPMPFC
