      SUBROUTINE GPMKTENDAD(KST,KEND,PTSPHY
     & ,PSLB2U1,PSLB2V1,PSLB2T1
     & ,PSLB2Q1,PSLB2O31,PSLB2L1
     & ,PSLB2I1,PSLB2A1
     & ,PSLB2U9,PSLB2V9,PSLB2T9
     & ,PSLB2Q9,PSLB2O39,PSLB2L9
     & ,PSLB2I9,PSLB2A9)


      USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,LGPO3    ,LGPL     ,
     &            LGPI     ,LGPA     ,LSPO3    ,LSPL     ,LSPI     ,
     &            LSPA

#ifdef DOC
!**** *GPMKTENDAD - Convert t+dt values to tendencies - adjoint

!     Purpose. Convert t+dt values to tendencies before calling
!     -------- ECMWF physics

!**   Interface.
!     ----------
!        *CALL* *GPMKTENDAD(...)*

!        Explicit arguments : see CPGLAG, all names the same
!        -------------------- except for DOCTOR norm modifications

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
!        J.F. Mahfouf  *ECMWF*

!     Modifications.
!     --------------
!      Original : 96-01-08 (From GPMKTEND)
!      Modified 98-01-09 by E. Holm : Introduced ozone
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      REAL PSLB2U1(NPROMA,NFLEVG)
      REAL PSLB2V1(NPROMA,NFLEVG)
      REAL PSLB2T1(NPROMA,NFLEVG)
      REAL PSLB2Q1(NPROMA,NFLEVG)
      REAL PSLB2O31(NPROMA,NFLEVG)
      REAL PSLB2L1(NPROMA,NFLEVG)
      REAL PSLB2I1(NPROMA,NFLEVG)
      REAL PSLB2A1(NPROMA,NFLEVG)
      REAL PSLB2U9(NPROMA,NFLEVG)
      REAL PSLB2V9(NPROMA,NFLEVG)
      REAL PSLB2T9(NPROMA,NFLEVG)
      REAL PSLB2Q9(NPROMA,NFLEVG)
      REAL PSLB2O39(NPROMA,NFLEVG)
      REAL PSLB2L9(NPROMA,NFLEVG)
      REAL PSLB2I9(NPROMA,NFLEVG)
      REAL PSLB2A9(NPROMA,NFLEVG)

!     ------------------------------------------------------------------

      DO JLEV=1,NFLEVG
        DO JROF=KST,KEND
          PSLB2T9(JROF,JLEV)=PSLB2T9(JROF,JLEV)-PSLB2T1(JROF,JLEV)
     &                      /PTSPHY
          PSLB2T1(JROF,JLEV)=PSLB2T1(JROF,JLEV)/PTSPHY
          PSLB2U9(JROF,JLEV)=PSLB2U9(JROF,JLEV)-PSLB2U1(JROF,JLEV)
     &                      /PTSPHY
          PSLB2U1(JROF,JLEV)=PSLB2U1(JROF,JLEV)/PTSPHY
          PSLB2V9(JROF,JLEV)=PSLB2V9(JROF,JLEV)-PSLB2V1(JROF,JLEV)
     &                      /PTSPHY
          PSLB2V1(JROF,JLEV)=PSLB2V1(JROF,JLEV)/PTSPHY
          PSLB2Q9(JROF,JLEV)=PSLB2Q9(JROF,JLEV)-PSLB2Q1(JROF,JLEV)
     &                      /PTSPHY
          PSLB2Q1(JROF,JLEV)=PSLB2Q1(JROF,JLEV)/PTSPHY
          IF(LSPO3.OR.LGPO3) THEN
            PSLB2O39(JROF,JLEV)=PSLB2O39(JROF,JLEV)-PSLB2O31(JROF,JLEV)
     &                        /PTSPHY
            PSLB2O31(JROF,JLEV)=PSLB2O31(JROF,JLEV)/PTSPHY
          ENDIF
          IF(LSPL.OR.LGPL) THEN
            PSLB2L9(JROF,JLEV)=PSLB2L9(JROF,JLEV)-PSLB2L1(JROF,JLEV)
     &                        /PTSPHY
            PSLB2L1(JROF,JLEV)=PSLB2L1(JROF,JLEV)/PTSPHY
          ENDIF
          IF(LSPI.OR.LGPI) THEN
            PSLB2I9(JROF,JLEV)=PSLB2I9(JROF,JLEV)-PSLB2I1(JROF,JLEV)
     &                        /PTSPHY
            PSLB2I1(JROF,JLEV)=PSLB2I1(JROF,JLEV)/PTSPHY
          ENDIF
          IF(LSPA.OR.LGPA) THEN
            PSLB2A9(JROF,JLEV)=PSLB2A9(JROF,JLEV)-PSLB2A1(JROF,JLEV)
     &                        /PTSPHY
            PSLB2A1(JROF,JLEV)=PSLB2A1(JROF,JLEV)/PTSPHY
          ENDIF
        ENDDO
      ENDDO    

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPMKTENDAD
