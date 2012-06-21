      SUBROUTINE ETRSTOM(PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPSPG,
     &                   PSPSPDG,PSPSVDG,
     &                   PPVOR,PPDIV,PPT,PPQ,PPSP,PPSPD,PPSVD,KBUFLEN)

!**** *etrstom * - transposition from vertical to horizontal spectral
!                 coefficients

!     Purpose.
!     --------
!              Transpose data from SPXXG arrays to SPxx arrays.
!              The semi-implicit calculations require vertical
!              columns of SPT, SPDIV, and restructured SPSP.


!**   Interface.
!     ----------
!        *call* *etrstom

!        Explicit arguments : PSPVORG - vorticity columns
!        -------------------- PSPDIVG - divergence columns
!                             PSPTG   - temperature columns
!                             PSPQG   - specific humidity columns
!                             PSPSPG  - surface pressure
!                             PSPSPDG - pressure departure columns (NHS)
!                             PSPSVDG - pseudo-vertical divergence columns (NHS)
!                             PPVOR   - distributed vorticity
!                             PPDIV   - distributed divergence
!                             PPT     - distributed temperature
!                             PPQ     - distributed humidity
!                             PPSP    - distributed surface pressure
!                             PPSPD   - distributed pressure departure
!                             PPSVD   - distributed pseudo-vertical divergence
!                             KBUFLEN - size of communication buffer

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
      USE YOMCT0   , ONLY : NPRTRN   ,LNHDYN
      USE YOMMP    , ONLY : NPRCIDS  ,NLAGB    ,NPTRSV   ,
     &            NUMLL    ,NPTRLL   ,
     &            MYSENDN  ,MYRECVV  ,MYSENDSETN,MYRECVSETV,
     &            MYSETV   ,MYSETN   ,
     &            NPSURF   ,NPSP     ,NSPEC2V
      USE YOMTAG   , ONLY : MTAGSM
      USE YOMMPI   , ONLY : MREALT

      IMPLICIT LOGICAL (L)

      REAL,INTENT(IN) :: PSPVORG(:,:), PSPDIVG(:,:)
      REAL,INTENT(IN) :: PSPTG  (:,:), PSPQG  (:,:)
      REAL,INTENT(IN) :: PSPSPG (:)
      REAL,INTENT(IN) :: PSPSPDG(:,:),PSPSVDG(:,:)

      REAL,INTENT(OUT) :: PPVOR(:,:),PPDIV(:,:)
      REAL,INTENT(OUT) :: PPT  (:,:),PPQ  (:,:)
      REAL,INTENT(OUT) :: PPSP (:)
      REAL,INTENT(OUT) :: PPSPD(:,:),PPSVD(:,:)
! === END OF INTERFACE BLOCK ===

      REAL ZCOMBUF(KBUFLEN)

!     ------------------------------------------------------------------
      IF (NPRTRN.EQ.1) THEN

!       If all PE's have all levels only a plain copy is necessary

        PPVOR(:,:)=PSPVORG(:,:)
        PPDIV(:,:)=PSPDIVG(:,:)
        PPT(:,:)=PSPTG(:,:)
        IF (.NOT.LGPQ) THEN
          PPQ(:,:)=PSPQG(:,:)
        ENDIF
        IF (NPSP.EQ.1) THEN
          PPSP(:)=PSPSPG(:)
        ENDIF
        IF (LNHDYN) THEN
          PPSPD(:,:)=PSPSPDG(:,:)
          PPSVD(:,:)=PSPSVDG(:,:)
        ENDIF
      ELSE

!  Transpose data used on local processor

        DO JVERSP=1,NSPEC2V
          ISP=NPTRSV(MYSETN)-1+JVERSP
          DO JL=1,NFLEVL
            IVERLL=NPTRLL(MYSETN)-1+JL
            PPVOR(JL,ISP)=PSPVORG(IVERLL,JVERSP)
            PPDIV(JL,ISP)=PSPDIVG(IVERLL,JVERSP)
            PPT(JL,ISP)=PSPTG(IVERLL,JVERSP)
            IF (.NOT.LGPQ) THEN
              PPQ(JL,ISP)=PSPQG(IVERLL,JVERSP)
            ENDIF
            IF (LNHDYN) THEN
              PPSPD(JL,ISP)=PSPSPDG(IVERLL,JVERSP)
              PPSVD(JL,ISP)=PSPSVDG(IVERLL,JVERSP)
            ENDIF
          ENDDO
        ENDDO
        IF (NPSP.EQ.1) THEN
          DO JVERSP=1,NSPEC2V
            ISP=NPTRSV(MYSETN)-1+JVERSP
            PPSP(ISP)=PSPSPG(JVERSP)
          ENDDO
        ENDIF
      ENDIF

!     Communicate with other processors


      DO JROCB=1,NPRTRN-1+NLAGB

!*   copy data to be sent into ZCOMBUF

        IF( JROCB .LT. NPRTRN )THEN

          ISEND=MYSENDN(JROCB)
          ISENDSET=MYSENDSETN(JROCB)
          IPOS=0
          DO JSP=1,NSPEC2V
            DO JL=NPTRLL(ISENDSET),NPTRLL(ISENDSET+1)-1
              IPOS=IPOS+1
              ZCOMBUF(IPOS)=PSPVORG(JL,JSP)
              IPOS=IPOS+1
              ZCOMBUF(IPOS)=PSPDIVG(JL,JSP)
              IPOS=IPOS+1
              ZCOMBUF(IPOS)=PSPTG(JL,JSP)
              IF (.NOT.LGPQ) THEN
                IPOS=IPOS+1
                ZCOMBUF(IPOS)=PSPQG(JL,JSP)
              ENDIF
              IF (LNHDYN) THEN
                IPOS=IPOS+1
                ZCOMBUF(IPOS)=PSPSPDG(JL,JSP)
                IPOS=IPOS+1
                ZCOMBUF(IPOS)=PSPSVDG(JL,JSP)
              ENDIF
            ENDDO
          ENDDO

          IF (NPSURF(ISENDSET).EQ.1) THEN
            DO JSP=1,NSPEC2V
              IPOS=IPOS+1
              ZCOMBUF(IPOS)=PSPSPG(JSP)
            ENDDO
          ENDIF

          IF (IPOS.GT.0) THEN
            IF (IPOS.GT.KBUFLEN) CALL ABOR1(
     &        ' ETRSTOM: MESSAGE LONGER THAN KBUFLEN')
            CALL MPE_SEND(ZCOMBUF,IPOS,MREALT,NPRCIDS(ISEND),
     &                    MTAGSM,0,0,0,IERR)
            IF (IERR.LT.0) CALL ABOR1(' ETRSTOM : ERROR IN MPE_SEND')
          ENDIF

        ENDIF

        IF (JROCB .GT. NLAGB) THEN

          IRECV=MYRECVV(JROCB-NLAGB)
          IRECVSET=MYRECVSETV(JROCB-NLAGB)
          ILRECV=0
          INSFREC=NPTRSV(IRECVSET+1)-NPTRSV(IRECVSET)
          IF ((NUMLL(MYSETV).GT.0.OR.NPSP.EQ.1).AND.INSFREC.GT.0) THEN

!*        receive message (if not empty)

            CALL MPE_RECV(ZCOMBUF,KBUFLEN,MREALT,NPRCIDS(IRECV),
     &                    MTAGSM,0,0,0,ILRECV,IRECVD,ITAGR,IERR)
            IF (IERR.LT.0) CALL ABOR1(' ETRSTOM : ERROR IN MPE_RECV')

!*        copy data from buffer to spectral arrays

            IPOS=0
            DO JSP=NPTRSV(IRECVSET),NPTRSV(IRECVSET+1)-1
              DO JL=1,NFLEVL
                IPOS=IPOS+1
                PPVOR(JL,JSP)=ZCOMBUF(IPOS)
                IPOS=IPOS+1
                PPDIV(JL,JSP)=ZCOMBUF(IPOS)
                IPOS=IPOS+1
                PPT(JL,JSP)=ZCOMBUF(IPOS)
                IF (.NOT.LGPQ) THEN
                  IPOS=IPOS+1
                  PPQ(JL,JSP)=ZCOMBUF(IPOS)
                ENDIF
                IF (LNHDYN) THEN
                  IPOS=IPOS+1
                  PPSPD(JL,JSP)=ZCOMBUF(IPOS)
                  IPOS=IPOS+1
                  PPSVD(JL,JSP)=ZCOMBUF(IPOS)
                ENDIF
              ENDDO
            ENDDO

            IF (NPSP.EQ.1) THEN
              DO JSP=NPTRSV(IRECVSET),NPTRSV(IRECVSET+1)-1
                IPOS=IPOS+1
                PPSP(JSP)=ZCOMBUF(IPOS)
              ENDDO
            ENDIF

            IF (ILRECV.NE.IPOS) THEN
              WRITE(6,*) MYSETV,'receiving',ILRECV,'expected',IPOS
              CALL ABOR1('ETRSTOM: RECEIVED MESSAGE NOT CORRECT LENGTH')
            ENDIF

          ENDIF

        ENDIF

      ENDDO


      RETURN
      END SUBROUTINE ETRSTOM
