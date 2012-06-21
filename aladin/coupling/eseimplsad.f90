      SUBROUTINE ESEIMPLSAD(KPROMA,KSTART,KPROF,PDT,PGM
     &    ,PUT0 ,PVT0 ,PTT0 ,PSPD0 ,PSVD0
     &    ,PUT0L,PVT0L,PTT0L,PSPD0L,PSP0L
     &    ,PVIDT0     ,PTT0M,PSPD0M,PSP0M
     &    ,PUSIC,PVSIC,PTSIC,PSPDSI,PSVDSI,PSPSIC)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIM   , ONLY : NFLEVG
      USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LNHDYN
      USE YOMCST   , ONLY : RG       ,RD
      USE YOMDYN   , ONLY : BETADT   ,SITR     ,VESL     ,XIDT
      USE YOMGEM   , ONLY : RSTRET

#ifdef DOC

!**** *ESEIMPLSAD*

!     Purpose.
!     --------
!      Compute the adjoint of the semi-implicit correction terms 
!      for large-scale fields

!**   Interface.
!     ----------
!        *CALL* *ESEIMPLSAD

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
!     C. Fischer

!     Modifications.
!     --------------
!        Original: 98-11-19
!                  after eseimpls from cycle AL09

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

!*        0.1. INITIALIZATION TO 0. FOR LOCAL ARRAYS
!

      ZSIT(:,:) = 0.
      ZSID(:,:) = 0.
      ZSITL(:,:) = 0.
      ZSIDL(:,:) = 0.
      ZSITM(:,:) = 0.
      ZSIDM(:,:) = 0.
      ZSISP(:) = 0.
      ZSISPL(:) = 0.
      ZSISPM(:) = 0.
      ZSIPD(:,:) = 0.
      ZSIPD9(:,:) = 0.
      ZSIPDL(:,:) = 0.
      ZSIVD(:,:) = 0.
      ZSIPDM(:,:) = 0.

      IF (LSLAG) THEN
        IF (LTWOTL) THEN
          ZBDT=(1.+VESL)*(1.+XIDT)
        ELSE
          ZBDT=BETADT*(1.+VESL)
        ENDIF
      ELSE
        ZBDT=BETADT
      ENDIF

      ZDIM = RG*RG/(RD*SITR)

!*       1.    SEMI-IMPLICIT.
!              --------------


      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          ZSIDL(JROF,JLEV)= -ZBDT*PUSIC(JROF,JLEV)*PDT*.5
          ZSIDM(JROF,JLEV)= -ZBDT*PVSIC(JROF,JLEV)*PDT*.5
          ZSIT(JROF,JLEV)= -ZBDT*PTSIC(JROF,JLEV)*PDT*.5
          IF(LNHDYN) THEN
            ZSIPD(JROF,JLEV)= -ZBDT*PSPDSI(JROF,JLEV)*PDT*.5
            ZSIVD(JROF,JLEV)= -ZBDT*PSVDSI(JROF,JLEV)*ZDIM*PDT*.5
          ENDIF
        ENDDO
      ENDDO

      DO JROF=KSTART,KPROF
        ZSISP(JROF)= -ZBDT*PSPSIC(JROF)*PDT*.5
      ENDDO


      IPROFS=KPROF-KSTART+1
      IF(LNHDYN) THEN

        WRITE(NULOUT,*) ' ADJOINT OF SEMI-IMPLICIT FOR THE ',
     &   'NON-HYDROSTATIC CASE IS NOT CODED '
        CALL ABOR1('ESEIMPLSAD: ERROR FOR NHS')

      ELSE

        CALL SIGAMAD(KPROMA,1,ZSIDM(KSTART,1),ZSITM(KSTART,1),
     &   ZSISPM(KSTART),IPROFS)
        CALL SIGAMAD(KPROMA,1,ZSIDL(KSTART,1),ZSITL(KSTART,1),
     &   ZSISPL(KSTART),IPROFS)
        CALL SITNUAD(KPROMA,1,ZSID(KSTART,1),ZSIT(KSTART,1),
     &   ZSISP(KSTART),IPROFS)

      ENDIF

      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          PVIDT0(JROF,JLEV)=PVIDT0(JROF,JLEV) -
     &     ZSID(JROF,JLEV)
     &     * RSTRET * RSTRET /(PGM(JROF)*PGM(JROF))
          PTT0L(JROF,JLEV)=PTT0L(JROF,JLEV) - ZSITL(JROF,JLEV)
          PTT0M(JROF,JLEV)=PTT0M(JROF,JLEV) - ZSITM(JROF,JLEV)
          IF(LNHDYN) THEN
            PSPD0(JROF,JLEV)=PSPD0(JROF,JLEV) - ZSIPD9(JROF,JLEV)
            PSVD0(JROF,JLEV)=PSVD0(JROF,JLEV) - ZSIVD (JROF,JLEV)
            PSPD0L(JROF,JLEV)=PSPD0L(JROF,JLEV)-ZSIPDL(JROF,JLEV)
            PSPD0M(JROF,JLEV)=PSPD0M(JROF,JLEV)-ZSIPDM(JROF,JLEV)
          ENDIF

        ENDDO
      ENDDO

      DO JROF=KSTART,KPROF
        PSP0L(JROF)=PSP0L(JROF) - ZSISPL(JROF)
        PSP0M(JROF)=PSP0M(JROF) - ZSISPM(JROF)
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ESEIMPLSAD
