      SUBROUTINE GPINISLB9AD(KST,KEND,LDADNMI
     & ,PUT0   ,PVT0     ,PTT0    ,PQT0   ,PO3T0   ,PLT0   ,PIT0 
     & ,PAT0   ,PSPT0  
     & ,PUT9   ,PVT9     ,PTT9    ,PQT9   ,PO3T9   ,PLT9   ,PIT9 
     & ,PAT9   ,PSPT9
     & ,PSLB2U9,PSLB2V9  ,PSLB2T9 ,PSLB2Q9,PSLB2O39,PSLB2L9,PSLB2I9
     & ,PSLB2A9,PSLB2SP9)


      USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,LGPO3    ,LGPL     ,
     &            LGPI     ,LGPA     ,LSPO3    ,LSPL     ,LSPI     ,
     &            LSPA
      USE YOMCT0   , ONLY : LTWOTL
      USE YOEPHY   , ONLY : LAGPHY

#ifdef DOC
!**** * GPINISLB9AD * - Initialisation of semi-lagrangian buffers

!                     - Adjoint -   

!     Purpose. Fill SL buffers at t-dt for lagged physics
!     -------- 

!**   Interface.
!     ----------
!        *CALL* *GPINISLB9AD(...)*

!        Explicit arguments : see CPGLAGAD
!        -------------------- 

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Jean-Francois Mahfouf  *ECMWF*

!     Modifications.
!     --------------
!      Original : 96-01-16 (From GPINISLB9)
!      Modifications : 96-09-24 (introduction of O3 + 2TSL option)
!      Modifications : 98-01-14 E. Holm (spectral ozone option)
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      REAL PUT0 (NPROMA,NFLEVG)
      REAL PVT0 (NPROMA,NFLEVG)
      REAL PTT0 (NPROMA,NFLEVG)
      REAL PQT0 (NPROMA,NFLEVG)
      REAL PO3T0(NPROMA,NFLEVG)
      REAL PLT0 (NPROMA,NFLEVG)
      REAL PIT0 (NPROMA,NFLEVG)
      REAL PAT0 (NPROMA,NFLEVG)
      REAL PSPT0(NPROMA)
      REAL PUT9 (NPROMA,NFLEVG)
      REAL PVT9 (NPROMA,NFLEVG)
      REAL PTT9 (NPROMA,NFLEVG)
      REAL PQT9 (NPROMA,NFLEVG)
      REAL PO3T9(NPROMA,NFLEVG)
      REAL PLT9 (NPROMA,NFLEVG)
      REAL PIT9 (NPROMA,NFLEVG)
      REAL PAT9 (NPROMA,NFLEVG)
      REAL PSPT9(NPROMA)
      REAL PSLB2U9  (NPROMA,NFLEVG)
      REAL PSLB2V9  (NPROMA,NFLEVG)
      REAL PSLB2T9  (NPROMA,NFLEVG)
      REAL PSLB2Q9  (NPROMA,NFLEVG)
      REAL PSLB2O39 (NPROMA,NFLEVG)
      REAL PSLB2L9  (NPROMA,NFLEVG)
      REAL PSLB2I9  (NPROMA,NFLEVG)
      REAL PSLB2A9  (NPROMA,NFLEVG)
      REAL PSLB2SP9 (NPROMA)

!*        FILL SEMI-LAGRANGIAN BUFFERS FOR LAGGED PHYSICS
!         -----------------------------------------------

      IF (LAGPHY .AND. .NOT.LDADNMI) THEN
        IF (LTWOTL) THEN
          DO JLEV=1,NFLEVG
            DO JROF=KST,KEND
              PUT0(JROF,JLEV)=PUT0(JROF,JLEV)+PSLB2U9(JROF,JLEV)
              PVT0(JROF,JLEV)=PVT0(JROF,JLEV)+PSLB2V9(JROF,JLEV)
              PTT0(JROF,JLEV)=PTT0(JROF,JLEV)+PSLB2T9(JROF,JLEV)
              PQT0(JROF,JLEV)=PQT0(JROF,JLEV)+PSLB2Q9(JROF,JLEV)
              IF(LSPO3.OR.LGPO3) THEN
                PO3T0(JROF,JLEV)=PO3T0(JROF,JLEV)+PSLB2O39(JROF,JLEV)
              ENDIF
              IF(LSPL.OR.LGPL) THEN
                PLT0(JROF,JLEV)=PLT0(JROF,JLEV)+PSLB2L9(JROF,JLEV)
              ENDIF   
              IF(LSPI.OR.LGPI) THEN
                PIT0(JROF,JLEV)=PIT0(JROF,JLEV)+PSLB2I9(JROF,JLEV)
              ENDIF   
              IF(LSPA.OR.LGPA) THEN
                PAT0(JROF,JLEV)=PAT0(JROF,JLEV)+PSLB2A9(JROF,JLEV)
              ENDIF   
            ENDDO
          ENDDO
          DO JROF=KST,KEND
            PSPT0(JROF)=PSPT0(JROF)+PSLB2SP9(JROF)
          ENDDO
        ELSE
          DO JLEV=1,NFLEVG
            DO JROF=KST,KEND
              PUT9(JROF,JLEV)=PUT9(JROF,JLEV)+PSLB2U9(JROF,JLEV)
              PVT9(JROF,JLEV)=PVT9(JROF,JLEV)+PSLB2V9(JROF,JLEV)
              PTT9(JROF,JLEV)=PTT9(JROF,JLEV)+PSLB2T9(JROF,JLEV)
              PQT9(JROF,JLEV)=PQT9(JROF,JLEV)+PSLB2Q9(JROF,JLEV)
              IF(LSPO3.OR.LGPO3) THEN
                PO3T9(JROF,JLEV)=PO3T9(JROF,JLEV)+PSLB2O39(JROF,JLEV)
              ENDIF
              IF(LSPL.OR.LGPL) THEN
                PLT9(JROF,JLEV)=PLT9(JROF,JLEV)+PSLB2L9(JROF,JLEV)
              ENDIF   
              IF(LSPI.OR.LGPI) THEN
                PIT9(JROF,JLEV)=PIT9(JROF,JLEV)+PSLB2I9(JROF,JLEV)
              ENDIF   
              IF(LSPA.OR.LGPA) THEN
                PAT9(JROF,JLEV)=PAT9(JROF,JLEV)+PSLB2A9(JROF,JLEV)
              ENDIF   
            ENDDO
          ENDDO
          DO JROF=KST,KEND
            PSPT9(JROF)=PSPT9(JROF)+PSLB2SP9(JROF)
          ENDDO
        ENDIF
      ENDIF   

      RETURN
      END SUBROUTINE GPINISLB9AD
