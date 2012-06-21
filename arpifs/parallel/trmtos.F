      SUBROUTINE TRMTOS(PPVOR,PPDIV,PPT,PPQ,PPO3,PPSP,PSPVORG,PSPDIVG,
     &                  PSPTG,PSPQG,PSPO3G,PSPSPG,KBUFLEN,KTYPE,LDFULLM)

!**** *trmtos * - Transposition from horizontal to vertical spectral
!                 coefficients

!     Purpose.
!     --------
!              Transpose data from SPXX arrays to SPxxG arrays.
!              The semi-implicit calculations require vertical
!              columns of PSPT, PSPDIV, and PSPSP.
!              This is done during the spectral space calculations.
!              This routine is the inverse of TRSTOM.


!**   Interface.
!     ----------
!        *call* *trmtos

!        Explicit arguments : PPVOR   -  distributed vorticity
!        -------------------- PPDIV   -  distributed divergence
!                             PPT     -  distributed temperature
!                             PPQ     -  distributed humidity
!                             PPO3    -  distributed ozone
!                             PPSP    -  distributed surface pressure
!                             PSPVORG -  vorticity columns
!                             PSPDIVG -  divergence columns
!                             PSPTG   -  temperature columns
!                             PSPQG   -  humidity columns
!                             PSPO3G  -  ozone columns
!                             PSPSPG  -  surface pressure
!                             KBUFLEN -  size of communication buffer
!                             KTYPE   -  1=transpose all fields
!                                        2=transpose T and Ps
!                                        3=do NOT transpose Ps
!                                        4=transpose only Div, T and Ps
!                             LDFULLM -  .T. if full m-columns are used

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
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original   : 95-10-01 
!        L. Isaksen : 96-02-20 NFLSURL,NFLSURG -> NFLSUR,NFLEVG
!        L. Isaksen : 96-05-05 Use for cvar-calculations too (KTYPE),
!                              interface block ,change data strucure
!        L. Isaksen : 96-12-12 New KTYPE added
!        E. Holm    : 97-08-20 Ozone included
!     ------------------------------------------------------------------



      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,LGPQ     ,LSPO3
      USE YOMCT0   , ONLY : NPROCB
      USE YOMMP    , ONLY : NPRCIDS  ,MYSETB   ,NLAGB    ,NPTRSV   ,
     &            NPTRSVF  ,NPTRLL   ,MYSENDB  ,MYRECVB  ,MYSENDSETB,
     &            MYRECVSETB,NPSURF   ,NPSP     ,NSPEC2V  ,NSPEC2VF
      USE YOMTAG   , ONLY : MTAGMS
      USE YOMMPI   , ONLY : MREALT
      USE YOMMPAUX , ONLY : TIMCOM
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL (L)

      INTEGER,INTENT(IN) :: KBUFLEN,KTYPE
      LOGICAL,INTENT(IN) :: LDFULLM

      REAL,INTENT(IN)    :: PPVOR(:,:),PPDIV(:,:)
      REAL,INTENT(IN)    :: PPT  (:,:),PPQ  (:,:)
      REAL,INTENT(IN)    :: PPO3 (:,:),PPSP (:)
      REAL,INTENT(OUT)   :: PSPVORG(:,:),PSPDIVG(:,:)
      REAL,INTENT(OUT)   :: PSPTG  (:,:),PSPQG  (:,:)
      REAL,INTENT(OUT)   :: PSPO3G (:,:),PSPSPG (:)
! === END OF INTERFACE BLOCK ===

      INTERFACE
#include "user_clock.h"
      END INTERFACE

      REAL ZCOMBUF(KBUFLEN)
      INTEGER IPTRSV(NPROCB+1)

!     ------------------------------------------------------------------

      IF (NPROCB.EQ.1) THEN

!       If all PE's have all levels only a plain copy is necessary

        IF (KTYPE.NE.2) THEN
          IF (KTYPE.NE.4) THEN
            PSPVORG(1:NFLEVG,:)=PPVOR(1:NFLEVG,:)
          ENDIF
          PSPDIVG(1:NFLEVG,:)=PPDIV(1:NFLEVG,:)
          PSPTG  (1:NFLEVG,:)=PPT  (1:NFLEVG,:)
          IF (.NOT.LGPQ.AND.KTYPE.NE.4) THEN
            PSPQG(1:NFLEVG,:)=PPQ(1:NFLEVG,:)
          ENDIF
          IF (LSPO3.AND.KTYPE.NE.4) THEN
            PSPO3G(1:NFLEVG,:)=PPO3(1:NFLEVG,:)
          ENDIF
        ELSE
          PSPTG(1:NFLEVG,:)=PPT(1:NFLEVG,:)
        ENDIF
        IF (NPSP.EQ.1.AND.KTYPE.NE.3) THEN
          PSPSPG(:)=PPSP(:)
        ENDIF
      ELSE
        IF (LDFULLM) THEN
          ISPEC2V=NSPEC2VF
          IPTRSV(:)=NPTRSVF(:)
        ELSE
          ISPEC2V=NSPEC2V
          IPTRSV(:)=NPTRSV(:)
        ENDIF

!       Transpose data used on local processor

        DO JVERSP=1,ISPEC2V
          ISP=IPTRSV(MYSETB)-1+JVERSP
          DO JL=1,NFLEVL
            IVERLL=NPTRLL(MYSETB)-1+JL
            IF (KTYPE.NE.2) THEN
              IF (KTYPE.NE.4) THEN
                PSPVORG(IVERLL,JVERSP)=PPVOR(JL,ISP)
              ENDIF
              PSPDIVG(IVERLL,JVERSP)=PPDIV(JL,ISP)
              PSPTG(IVERLL,JVERSP)=PPT(JL,ISP)
              IF (.NOT.LGPQ.AND.KTYPE.NE.4) THEN
                PSPQG(IVERLL,JVERSP)=PPQ(JL,ISP)
              ENDIF
              IF (LSPO3.AND.KTYPE.NE.4) THEN
                PSPO3G(1:NFLEVG,:)=PPO3(1:NFLEVG,:)
              ENDIF
            ELSE
              PSPTG(IVERLL,JVERSP)=PPT(JL,ISP)
            ENDIF
          ENDDO
        ENDDO
        IF (NPSP.EQ.1.AND.KTYPE.NE.3) THEN
          DO JVERSP=1,ISPEC2V
            ISP=IPTRSV(MYSETB)-1+JVERSP
            PSPSPG(JVERSP)=PPSP(ISP)
          ENDDO
        ENDIF

        CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK)

        DO JROCB=1,NPROCB-1+NLAGB

!*      Copy data to be sent into communication buffer

          IF (JROCB.LT.NPROCB) THEN

            ISENDSET=MYSENDSETB(JROCB)
            ISEND=MYSENDB(JROCB)
            IPOS=0
            DO JSP=IPTRSV(ISENDSET),IPTRSV(ISENDSET+1)-1
              DO JL=1,NFLEVL
                IF (KTYPE.NE.2) THEN
                  IF (KTYPE.NE.4) THEN
                    IPOS=IPOS+1
                    ZCOMBUF(IPOS)=PPVOR(JL,JSP)
                  ENDIF
                  IPOS=IPOS+1
                  ZCOMBUF(IPOS)=PPDIV(JL,JSP)
                  IPOS=IPOS+1
                  ZCOMBUF(IPOS)=PPT(JL,JSP)
                  IF (.NOT.LGPQ.AND.KTYPE.NE.4) THEN
                    IPOS=IPOS+1
                    ZCOMBUF(IPOS)=PPQ(JL,JSP)
                  ENDIF
                  IF (LSPO3.AND.KTYPE.NE.4) THEN
                    IPOS=IPOS+1
                    ZCOMBUF(IPOS)=PPO3(JL,JSP)
                  ENDIF
                ELSE
                  IPOS=IPOS+1
                  ZCOMBUF(IPOS)=PPT(JL,JSP)
                ENDIF
              ENDDO
            ENDDO

            IF (NPSP.EQ.1.AND.KTYPE.NE.3) THEN
              DO JSP=IPTRSV(ISENDSET),IPTRSV(ISENDSET+1)-1
                IPOS=IPOS+1
                ZCOMBUF(IPOS)=PPSP(JSP)
              ENDDO
            ENDIF

            IF (IPOS.GT.0) THEN
              IF (IPOS.GT.KBUFLEN) CALL ABOR1(
     &         ' TRMTOS: MESSAGE LONGER THAN KBUFLEN')
              CALL MPE_SEND(ZCOMBUF,IPOS,MREALT,NPRCIDS(ISEND),
     &         MTAGMS,0,0,0,IERR)
              IF (IERR.LT.0)  CALL ABOR1(' TRMTOS : ERROR IN MPE_SEND')
            ENDIF

          ENDIF

          IF (JROCB.GT.NLAGB) THEN

            IRECV=MYRECVB(JROCB-NLAGB)
            IRECVSET=MYRECVSETB(JROCB-NLAGB)
            ILRECV=0
            IF (IPTRSV(MYSETB).LT.IPTRSV(MYSETB+1)) THEN

!*          receive message (if not empty)

              CALL MPE_RECV(ZCOMBUF,KBUFLEN,MREALT,NPRCIDS(IRECV),
     &         MTAGMS,0,0,0,ILRECV,IRECVD,MTAGMS,IERR)
              IF (IERR.LT.0)  CALL ABOR1(' TRMTOS : ERROR IN MPE_RECV')

!*          copy data from buffer global vertical arrays

              IPOS=0
              DO JSP=1,ISPEC2V
                DO JL=NPTRLL(IRECVSET),NPTRLL(IRECVSET+1)-1
                  IF (KTYPE.NE.2) THEN
                    IF (KTYPE.NE.4) THEN
                      IPOS=IPOS+1
                      PSPVORG(JL,JSP)=ZCOMBUF(IPOS)
                    ENDIF
                    IPOS=IPOS+1
                    PSPDIVG(JL,JSP)=ZCOMBUF(IPOS)
                    IPOS=IPOS+1
                    PSPTG(JL,JSP)=ZCOMBUF(IPOS)
                    IF (.NOT.LGPQ.AND.KTYPE.NE.4) THEN
                      IPOS=IPOS+1
                      PSPQG(JL,JSP)=ZCOMBUF(IPOS)
                    ENDIF
                    IF (LSPO3.AND.KTYPE.NE.4) THEN
                      IPOS=IPOS+1
                      PSPO3G(JL,JSP)=ZCOMBUF(IPOS)
                    ENDIF
                  ELSE
                    IPOS=IPOS+1
                    PSPTG(JL,JSP)=ZCOMBUF(IPOS)
                  ENDIF
                ENDDO
              ENDDO

              IF (NPSURF(IRECVSET).EQ.1.AND.KTYPE.NE.3) THEN
                DO JSP=1,ISPEC2V
                  IPOS=IPOS+1
                  PSPSPG(JSP)=ZCOMBUF(IPOS)
                ENDDO
              ENDIF

              IF (ILRECV.NE.IPOS) THEN
                WRITE(NULOUT,*) MYSETB,' receiving ',ILRECV,'expected',
     &           IPOS
                CALL ABOR1('TRMTOS: RECEIVED MESSAGE NOT CORRECT 
     &           LENGTH')
              ENDIF

            ENDIF

          ENDIF

        ENDDO

        CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK2)
        TIMCOM(6)=TIMCOM(6)+ZCLOCK2-ZCLOCK
      ENDIF

      RETURN
      END SUBROUTINE TRMTOS
