      SUBROUTINE ESEIMPLS(KPROMA,KSTART,KPROF,PDT,PGM
     &    ,PUT0 ,PVT0 ,PTT0 ,PSPD0 ,PSVD0
     &    ,PUT0L,PVT0L,PTT0L,PSPD0L,PSP0L
     &    ,PVIDT0     ,PTT0M,PSPD0M,PSP0M
     &    ,PUSIC,PVSIC,PTSIC,PSPDSI,PSVDSI,PSPSIC)


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LNHDYN
      USE YOMCST   , ONLY : RG       ,RD
      USE YOMDYN   , ONLY : BETADT   ,SITR     ,VESL     ,XIDT
      USE YOMGEM   , ONLY : RSTRET

#ifdef DOC

!**** *ESEIMPLS*

!     Purpose.
!     --------
!      Compute semi-implicit correction terms for large-scale fields

!**   Interface.
!     ----------
!        *CALL* *ESEIMPLS

!        Explicit arguments :
!        --------------------


!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ALADIN documentation

!     Author.
!     -------
!     G. Radnoti

!     Modifications.
!     --------------
!        Original: 94-01-18
!        01-04-93 M.Janousek - implementation of the decentering param. for SL
!        10-02-95 R.Bubnova  - implementation of the non hydrostatic S.-I.
!        Modified 96-06-12 : L.D. ->AL06

#endif

      IMPLICIT LOGICAL (L)


!     ------------------------------------------------------------------

!*       0.    ARGUMENTS.
!              ----------
      REAL PGM   (KPROMA)
      REAL PUT0  (KPROMA,NFLEVG), PVT0  (KPROMA,NFLEVG)
      REAL PTT0  (KPROMA,NFLEVG)
      REAL PSPD0 (KPROMA,NFLEVG), PSVD0 (KPROMA,NFLEVG)
      REAL PTT0L (KPROMA,NFLEVG), PTT0M (KPROMA,NFLEVG)
      REAL PVIDT0(KPROMA,NFLEVG)
      REAL PUT0L (KPROMA,NFLEVG), PVT0L (KPROMA,NFLEVG)
      REAL PSPD0L(KPROMA,NFLEVG), PSPD0M(KPROMA,NFLEVG)
      REAL PSP0L (KPROMA)      , PSP0M(KPROMA)

      REAL PUSIC (KPROMA,NFLEVG), PVSIC (KPROMA,NFLEVG)
      REAL PTSIC (KPROMA,NFLEVG)
      REAL PSPDSI(KPROMA,NFLEVG), PSVDSI(KPROMA,NFLEVG)
      REAL PSPSIC(KPROMA      )

      REAL ZSIT  (KPROMA,NFLEVG), ZSID  (KPROMA,NFLEVG)
      REAL ZSITL (KPROMA,NFLEVG), ZSIDL (KPROMA,NFLEVG)
      REAL ZSITM (KPROMA,NFLEVG), ZSIDM (KPROMA,NFLEVG)
      REAL ZSISP (KPROMA      )
      REAL ZSISPL(KPROMA      ), ZSISPM(KPROMA       )
      REAL ZSIPD (KPROMA,NFLEVG), ZSIPD9(KPROMA,NFLEVG)
      REAL ZSIPDL(KPROMA,NFLEVG), ZSIVD (KPROMA,NFLEVG)
      REAL ZSIPDM(KPROMA,NFLEVG)

      IF (LSLAG) THEN
        IF (LTWOTL) THEN
          ZBDT=(1.+VESL)*(1.+XIDT)
        ELSE
          ZBDT=BETADT*(1.+VESL)
        ENDIF
      ELSE
        ZBDT=BETADT
      ENDIF

!*       1.    SEMI-IMPLICIT.
!              --------------



      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          ZSID(JROF,JLEV)=-PVIDT0(JROF,JLEV)
     &     * RSTRET * RSTRET /(PGM(JROF)*PGM(JROF))
          ZSITL(JROF,JLEV)=-PTT0L(JROF,JLEV)
          ZSITM(JROF,JLEV)=-PTT0M(JROF,JLEV)
          IF(LNHDYN) THEN
            ZSIPD9(JROF,JLEV)=-PSPD0(JROF,JLEV)
            ZSIVD (JROF,JLEV)=-PSVD0(JROF,JLEV)
            ZSIPDL(JROF,JLEV)=-PSPD0L(JROF,JLEV)
            ZSIPDM(JROF,JLEV)=-PSPD0M(JROF,JLEV)
          ENDIF

        ENDDO
      ENDDO

      DO JROF=KSTART,KPROF
        ZSISPL(JROF)=-PSP0L(JROF)
        ZSISPM(JROF)=-PSP0M(JROF)
      ENDDO

      IPROFS=KPROF-KSTART+1
      IF(LNHDYN) THEN
        ZDIM = RG*RG/(RD*SITR)

        CALL SIPTP(KPROMA,1,ZSID(KSTART,1),ZSIVD(KSTART,1),
     &   ZSIPD(KSTART,1),ZSIT(KSTART,1),ZSISP(KSTART),IPROFS)
        CALL SIDD (KPROMA,1,ZSIDL(KSTART,1),ZSIVD(KSTART,1),
     &   ZSIPDL(KSTART,1),ZSITL(KSTART,1),ZSISPL(KSTART),IPROFS)
        CALL SIDD (KPROMA,1,ZSIDM(KSTART,1),ZSIVD(KSTART,1),
     &   ZSIPDM(KSTART,1),ZSITM(KSTART,1),ZSISPM(KSTART),IPROFS)
        CALL SEVE (KPROMA,1,ZSIPD9(KSTART,1),ZSIVD(KSTART,1),IPROFS)

      ELSE

        CALL SITNU(KPROMA,1,ZSID(KSTART,1),ZSIT(KSTART,1),
     &   ZSISP(KSTART),IPROFS)
        CALL SIGAM(KPROMA,1,ZSIDL(KSTART,1),ZSITL(KSTART,1),
     &   ZSISPL(KSTART),IPROFS)
        CALL SIGAM(KPROMA,1,ZSIDM(KSTART,1),ZSITM(KSTART,1),
     &   ZSISPM(KSTART),IPROFS)

      ENDIF

      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          PUSIC(JROF,JLEV)= -ZBDT*ZSIDL(JROF,JLEV)*PDT*.5
          PVSIC(JROF,JLEV)= -ZBDT*ZSIDM(JROF,JLEV)*PDT*.5
          PTSIC(JROF,JLEV)= -ZBDT*ZSIT(JROF,JLEV)*PDT*.5
          IF(LNHDYN) THEN
            PSPDSI(JROF,JLEV)= -ZBDT*ZSIPD(JROF,JLEV)*PDT*.5
            PSVDSI(JROF,JLEV)= -ZBDT*ZSIVD(JROF,JLEV)*ZDIM*PDT*.5
          ENDIF
        ENDDO
      ENDDO

      DO JROF=KSTART,KPROF
        PSPSIC(JROF)= -ZBDT*ZSISP(JROF)*PDT*.5
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ESEIMPLS
