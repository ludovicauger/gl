      SUBROUTINE ETRMTOS(PPVOR,PPDIV,PPT,PPQ,PPSP,PPSPD,PPSVD,
     &                   PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPSPG,
     &                   PSPSPDG,PSPSVDG,KBUFLEN)

!**** *etrmtos * - transposition from horizontal to vertical spectral
!                 coefficients

!     Purpose.
!     --------
!              Transpose data from SPXX arrays to SPxxG arrays.
!              The semi-implicit calculations require vertical
!              columns of PSPT, PSPDIV, and PSPSP.


!**   Interface.
!     ----------
!        *call* *etrmtos

!        Explicit arguments : PPVOR   -  distributed vorticity
!        -------------------- PPDIV   -  distributed divergence
!                             PPT     -  distributed temperature
!                             PPQ     -  distributed humidity
!                             PPSP    -  distributed surface pressure
!                             PPSPD   -  distributed pressure departure (NHS)
!                             PPSVD   -  distributed vertical divergence (NHS)
!                             PSPVORG -  vorticity columns
!                             PSPDIVG -  divergence columns
!                             PSPTG   -  temperature columns
!                             PSPQG   -  humidity columns
!                             PSPSPG  -  surface pressure
!                             PSPSPDG -  pressure departure columns
!                             PSPSVDG -  vertical divergence columns
!                             KBUFLEN -  size of communication buffer

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original: 96-05-17 
!        98-07_10 J. Boutahar Phasing with cy19 of arpege IFS
!        98-12-09 C.Fischer Phasing with CY20 (removal of NPROCB etc ...)
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVL   ,LGPQ
      USE YOMCT0   , ONLY : NPRTRV   ,LNHDYN
      USE YOMMP    , ONLY : NPRCIDS  ,NLAGB    ,NPTRSV   ,
     &            NPTRLL   ,MYSETV   ,MYSETN   ,
     &            MYSENDV  ,MYRECVV  ,MYSENDSETV,MYRECVSETV,
     &            MYSENDN  ,MYRECVN  ,MYSENDSETN,MYRECVSETN,
     &            NPSURF   ,NPSP     ,NSPEC2V
      USE YOMTAG   , ONLY : MTAGMS
      USE YOMMPI   , ONLY : MREALT

      IMPLICIT LOGICAL (L)

      REAL,INTENT(IN)  :: PPVOR(:,:),PPDIV(:,:)
      REAL,INTENT(IN)  :: PPT(:,:),PPQ(:,:),PPSP(:)
      REAL,INTENT(IN)  :: PPSPD(:,:),PPSVD(:,:)
      REAL,INTENT(OUT) :: PSPVORG(:,:),PSPDIVG (:,:)
      REAL,INTENT(OUT) :: PSPTG (:,:),PSPQG (:,:)
      REAL,INTENT(OUT) :: PSPSPG (:)
      REAL,INTENT(OUT) :: PSPSPDG(:,:),PSPSVDG(:,:)
! === END OF INTERFACE BLOCK ===
      REAL ZCOMBUF(KBUFLEN)


!     ------------------------------------------------------------------

      IF (NPRTRV.EQ.1) THEN

!       If all PE's have all levels only a plain copy is necessary

        PSPVORG(:,:)=PPVOR(:,:)
        PSPDIVG(:,:)=PPDIV(:,:)
        PSPTG  (:,:)=PPT  (:,:)
        IF (.NOT.LGPQ) THEN
          PSPQG(:,:)=PPQ(:,:)
        ENDIF
        IF (LNHDYN) THEN
          PSPSPDG(:,:)=PPSPD(:,:)
          PSPSVDG(:,:)=PPSVD(:,:)
        ENDIF
        IF (NPSP.EQ.1) THEN
          PSPSPG (:)=PPSP(:)
        ENDIF
      ELSE

!  Transpose data used on local processor

        DO JVERSP=1,NSPEC2V
          ISP=NPTRSV(MYSETV)-1+JVERSP
          DO JL=1,NFLEVL
            IVERLL=NPTRLL(MYSETV)-1+JL
            PSPVORG(IVERLL,JVERSP)=PPVOR(JL,ISP)
            PSPDIVG(IVERLL,JVERSP)=PPDIV(JL,ISP)
            PSPTG(IVERLL,JVERSP)=PPT(JL,ISP)
            IF (.NOT.LGPQ) THEN
              PSPQG(IVERLL,JVERSP)=PPQ(JL,ISP)
            ENDIF
            IF (LNHDYN) THEN
              PSPSPDG(IVERLL,JVERSP)=PPSPD(JL,ISP)
              PSPSVDG(IVERLL,JVERSP)=PPSVD(JL,ISP)
            ENDIF
          ENDDO
        ENDDO
        IF (NPSP.EQ.1) THEN
          DO JVERSP=1,NSPEC2V
            ISP=NPTRSV(MYSETV)-1+JVERSP
            PSPSPG(JVERSP)=PPSP(ISP)
          ENDDO
        ENDIF
      ENDIF


      DO JROCB=1,NPRTRV-1+NLAGB

!*      Copy data to be sent into communication buffer

        IF (JROCB.LT.NPRTRV) THEN

          ISENDSET=MYSENDSETV(JROCB)
          ISEND=MYSENDV(JROCB)
          IPOS=0
          DO JSP=NPTRSV(ISENDSET),NPTRSV(ISENDSET+1)-1
            DO JL=1,NFLEVL
              IPOS=IPOS+1
              ZCOMBUF(IPOS)=PPVOR(JL,JSP)
              IPOS=IPOS+1
              ZCOMBUF(IPOS)=PPDIV(JL,JSP)
              IPOS=IPOS+1
              ZCOMBUF(IPOS)=PPT(JL,JSP)
              IF (.NOT.LGPQ) THEN
                IPOS=IPOS+1
                ZCOMBUF(IPOS)=PPQ(JL,JSP)
              ENDIF
              IF (LNHDYN) THEN
                IPOS=IPOS+1
                ZCOMBUF(IPOS)=PPSPD(JL,ISP)
                IPOS=IPOS+1
                ZCOMBUF(IPOS)=PPSVD(JL,ISP)
              ENDIF 
            ENDDO
          ENDDO

          IF (NPSP.EQ.1) THEN
            DO JSP=NPTRSV(ISENDSET),NPTRSV(ISENDSET+1)-1
              IPOS=IPOS+1
              ZCOMBUF(IPOS)=PPSP(JSP)
            ENDDO
          ENDIF

          IF (IPOS.GT.0) THEN
            IF (IPOS.GT.KBUFLEN) CALL ABOR1(
     &        ' ETRMTOS: MESSAGE LONGER THAN KBUFLEN')
            CALL MPE_SEND(ZCOMBUF,IPOS,MREALT,NPRCIDS(ISEND),
     &                    MTAGMS,0,0,0,IERR)
            IF (IERR.LT.0) CALL ABOR1(' ETRMTOS : ERROR IN MPE_SEND')
          ENDIF

        ENDIF

        IF (JROCB.GT.NLAGB) THEN

          IRECV=MYRECVN(JROCB-NLAGB)
          IRECVSET=MYRECVSETN(JROCB-NLAGB)
          ILRECV=0
          IF (NPTRSV(MYSETN).LT.NPTRSV(MYSETN+1)) THEN

!*          receive message (if not empty)

            CALL MPE_RECV(ZCOMBUF,KBUFLEN,MREALT,NPRCIDS(IRECV),
     &                    MTAGMS,0,0,0,ILRECV,IRECVD,MTAGMS,IERR)
            IF (IERR.LT.0) CALL ABOR1(' ETRMTOS : ERROR IN MPE_RECV')

!*          copy data from buffer global vertical arrays

            IPOS=0
            DO JSP=1,NSPEC2V
              DO JL=NPTRLL(IRECVSET),NPTRLL(IRECVSET+1)-1
                IPOS=IPOS+1
                PSPVORG(JSP,JL)=ZCOMBUF(IPOS)
                IPOS=IPOS+1
                PSPDIVG(JSP,JL)=ZCOMBUF(IPOS)
                IPOS=IPOS+1
                PSPTG(JSP,JL)=ZCOMBUF(IPOS)
                IF (.NOT.LGPQ) THEN
                  IPOS=IPOS+1
                  PSPQG(JSP,JL)=ZCOMBUF(IPOS)
                ENDIF
                IF (LNHDYN) THEN
                  IPOS=IPOS+1
                  PSPSPDG(JSP,JL)=ZCOMBUF(IPOS)
                  IPOS=IPOS+1
                  PSPSVDG(JSP,JL)=ZCOMBUF(IPOS)
                ENDIF
              ENDDO
            ENDDO

            IF (NPSURF(IRECVSET).EQ.1) THEN
              DO JSP=1,NSPEC2V
                IPOS=IPOS+1
                PSPSPG(JSP)=ZCOMBUF(IPOS)
              ENDDO
            ENDIF

            IF (ILRECV.NE.IPOS) THEN
              WRITE(6,*) MYSETN,' receiving ',ILRECV,'expected',IPOS
              CALL ABOR1('ETRMTOS: RECEIVED MESSAGE NOT CORRECT LENGTH')
            ENDIF

          ENDIF

        ENDIF

      ENDDO


      RETURN
      END SUBROUTINE ETRMTOS
