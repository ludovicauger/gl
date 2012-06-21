      SUBROUTINE TRSTOM(PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPO3G,PSPSPG,
     &                  PPVOR,PPDIV,PPT,PPQ,PPO3,PPSP,
     &                  KBUFLEN,KTYPE,LDFULLM,LDNEEDPS)

!**** *trstom * - Transposition from vertical to horizontal spectral
!                 coefficients

!     Purpose.
!     --------
!              Transpose data from SPXXG arrays to SPxx arrays.
!              The semi-implicit calculations require vertical
!              columns of SPT, SPDIV, and restructured SPSP.
!              This routine is called during the spectral computations.
!              This routine is the inverse of TRMTOS.


!**   Interface.
!     ----------
!        *call* *trstom(...)

!        Explicit arguments : PSPVORG - vorticity columns
!        -------------------- PSPDIVG - divergence columns
!                             PSPTG   - temperature columns
!                             PSPQG   - humidity columns
!                             PSPO3G  - ozone columns
!                             PSPSPG  - surface pressure
!                             PPVOR   - distributed vorticity
!                             PPDIV   - distributed divergence
!                             PPT     - distributed temperature
!                             PPQ     - distributed humidity
!                             PPO3    - distributed ozone
!                             PPSP    - distributed surface pressure
!                             KBUFLEN - size of communication buffer
!                             KTYPE   - 1=transpose all fields
!                                       2=transpose T and Ps
!                                       3=do NOT transpose Ps
!                                       4=transpose only Div, T and Ps
!                             LDFULLM -  .T. if full m-columns are used
!                             LDNEEDPS-  .T. if all PE's recv Ps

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
!        L. Isaksen : 96-05-05 Use for cvar-calculations too (KTYPE),
!                              interface block, change data structure
!        L. Isaksen : 96-12-12 New KTYPE added
!        E. Holm    : 97-08-20 Ozone included
!     ------------------------------------------------------------------



      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,LGPQ     ,LSPO3
      USE YOMCT0   , ONLY : NPROCB
      USE YOMMP    , ONLY : NPRCIDS  ,MYSETB   ,NLAGB    ,NPTRSV   ,
     &            NPTRSVF  ,NUMLL    ,NPTRLL   ,MYSENDB  ,MYRECVB  ,
     &            MYSENDSETB,MYRECVSETB,NPSURF   ,NPSP     ,NSPEC2V  ,
     &            NSPEC2VF
      USE YOMTAG   , ONLY : MTAGSM
      USE YOMMPI   , ONLY : MREALT
      USE YOMMPAUX , ONLY : TIMCOM
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL (L)
      INTEGER,INTENT(IN) :: KBUFLEN,KTYPE
      LOGICAL,INTENT(IN) :: LDFULLM,LDNEEDPS

      REAL,INTENT(IN)    :: PSPVORG(:,:), PSPDIVG(:,:)
      REAL,INTENT(IN)    :: PSPTG  (:,:), PSPQG  (:,:)
      REAL,INTENT(IN)    :: PSPO3G (:,:), PSPSPG (:)

      REAL,INTENT(OUT)   :: PPVOR(:,:),PPDIV(:,:)
      REAL,INTENT(OUT)   :: PPT  (:,:),PPQ  (:,:)
      REAL,INTENT(OUT)   :: PPO3 (:,:),PPSP (:)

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
            PPVOR(1:NFLEVG,:)=PSPVORG(1:NFLEVG,:)
          ENDIF
          PPDIV(1:NFLEVG,:)=PSPDIVG(1:NFLEVG,:)
          PPT(1:NFLEVG,:)=PSPTG(1:NFLEVG,:)
          IF (.NOT.LGPQ.AND.KTYPE.NE.4) THEN
            PPQ(1:NFLEVG,:)=PSPQG(1:NFLEVG,:)
          ENDIF
          IF (LSPO3.AND.KTYPE.NE.4) THEN
            PPO3(1:NFLEVG,:)=PSPO3G(1:NFLEVG,:)
          ENDIF
        ELSE
          PPT(1:NFLEVG,:)=PSPTG(1:NFLEVG,:)
        ENDIF
        IF (KTYPE.NE.3.OR.LDNEEDPS) THEN
          PPSP(:)=PSPSPG(:)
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
                PPVOR(JL,ISP)=PSPVORG(IVERLL,JVERSP)
              ENDIF
              PPDIV(JL,ISP)=PSPDIVG(IVERLL,JVERSP)
              PPT(JL,ISP)=PSPTG(IVERLL,JVERSP)
              IF (.NOT.LGPQ.AND.KTYPE.NE.4) THEN
                PPQ(JL,ISP)=PSPQG(IVERLL,JVERSP)
              ENDIF
              IF (LSPO3.AND.KTYPE.NE.4) THEN
                PPO3(JL,ISP)=PSPO3G(IVERLL,JVERSP)
              ENDIF
            ELSE
              PPT(JL,ISP)=PSPTG(IVERLL,JVERSP)
            ENDIF
          ENDDO
        ENDDO
        IF ((NPSP.EQ.1.AND.KTYPE.NE.3).OR.LDNEEDPS) THEN
          DO JVERSP=1,ISPEC2V
            ISP=IPTRSV(MYSETB)-1+JVERSP
            PPSP(ISP)=PSPSPG(JVERSP)
          ENDDO
        ENDIF

!       Communicate with other processors

        CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK)

        DO JROCB=1,NPROCB-1+NLAGB

!*   copy data to be sent into ZCOMBUF

          IF (JROCB .LT. NPROCB) THEN

            ISEND=MYSENDB(JROCB)
            ISENDSET=MYSENDSETB(JROCB)
            IPOS=0
            DO JSP=1,ISPEC2V
              DO JL=NPTRLL(ISENDSET),NPTRLL(ISENDSET+1)-1
                IF (KTYPE.NE.2) THEN
                  IF (KTYPE.NE.4) THEN
                    IPOS=IPOS+1
                    ZCOMBUF(IPOS)=PSPVORG(JL,JSP)
                  ENDIF
                  IPOS=IPOS+1
                  ZCOMBUF(IPOS)=PSPDIVG(JL,JSP)
                  IPOS=IPOS+1
                  ZCOMBUF(IPOS)=PSPTG(JL,JSP)
                  IF (.NOT.LGPQ.AND.KTYPE.NE.4) THEN
                    IPOS=IPOS+1
                    ZCOMBUF(IPOS)=PSPQG(JL,JSP)
                  ENDIF
                  IF (LSPO3.AND.KTYPE.NE.4) THEN
                    IPOS=IPOS+1
                    ZCOMBUF(IPOS)=PSPO3G(JL,JSP)
                  ENDIF
                ELSE
                  IPOS=IPOS+1
                  ZCOMBUF(IPOS)=PSPTG(JL,JSP)
                ENDIF
              ENDDO
            ENDDO

            IF ((NPSURF(ISENDSET).EQ.1.AND.KTYPE.NE.3).OR.LDNEEDPS) THEN
              DO JSP=1,ISPEC2V
                IPOS=IPOS+1
                ZCOMBUF(IPOS)=PSPSPG(JSP)
              ENDDO
            ENDIF

            IF (IPOS.GT.0) THEN
              IF (IPOS.GT.KBUFLEN)  CALL ABOR1(
     &         ' TRSTOM: MESSAGE LONGER THAN KBUFLEN')
              CALL MPE_SEND(ZCOMBUF,IPOS,MREALT,NPRCIDS(ISEND),
     &         MTAGSM,0,0,0,IERR)
              IF (IERR.LT.0) CALL ABOR1(' TRSTOM : ERROR IN MPE_SEND')
            ENDIF

          ENDIF

          IF (JROCB .GT. NLAGB) THEN

            IRECV=MYRECVB(JROCB-NLAGB)
            IRECVSET=MYRECVSETB(JROCB-NLAGB)
            ILRECV=0
            INSFREC=IPTRSV(IRECVSET+1)-IPTRSV(IRECVSET)
            LLRECV=NUMLL(MYSETB).GT.0.OR.
     &       ((NPSP.EQ.1.AND.KTYPE.NE.3).OR.LDNEEDPS)
            IF (LLRECV.AND.INSFREC.GT.0) THEN

!*        receive message (if not empty)

              CALL MPE_RECV(ZCOMBUF,KBUFLEN,MREALT,NPRCIDS(IRECV),
     &         MTAGSM,0,0,0,ILRECV,IRECVD,ITAGR,IERR)
              IF (IERR.LT.0) CALL ABOR1(' TRSTOM : ERROR IN MPE_RECV')

!*        copy data from buffer to spectral arrays

              IPOS=0
              DO JSP=IPTRSV(IRECVSET),IPTRSV(IRECVSET+1)-1
                DO JL=1,NFLEVL
                  IF (KTYPE.NE.2) THEN
                    IF (KTYPE.NE.4) THEN
                      IPOS=IPOS+1
                      PPVOR(JL,JSP)=ZCOMBUF(IPOS)
                    ENDIF
                    IPOS=IPOS+1
                    PPDIV(JL,JSP)=ZCOMBUF(IPOS)
                    IPOS=IPOS+1
                    PPT(JL,JSP)=ZCOMBUF(IPOS)
                    IF (.NOT.LGPQ.AND.KTYPE.NE.4) THEN
                      IPOS=IPOS+1
                      PPQ(JL,JSP)=ZCOMBUF(IPOS)
                    ENDIF
                    IF (LSPO3.AND.KTYPE.NE.4) THEN
                      IPOS=IPOS+1
                      PPO3(JL,JSP)=ZCOMBUF(IPOS)
                    ENDIF
                  ELSE
                    IPOS=IPOS+1
                    PPT(JL,JSP)=ZCOMBUF(IPOS)
                  ENDIF
                ENDDO
              ENDDO

              IF ((NPSP.EQ.1.AND.KTYPE.NE.3).OR.LDNEEDPS) THEN
                DO JSP=IPTRSV(IRECVSET),IPTRSV(IRECVSET+1)-1
                  IPOS=IPOS+1
                  PPSP(JSP)=ZCOMBUF(IPOS)
                ENDDO
              ENDIF

              IF (ILRECV.NE.IPOS) THEN
                WRITE(NULOUT,*) MYSETB,'receiving',ILRECV,'expected',
     &           IPOS
                CALL ABOR1('TRSTOM: RECEIVED MESSAGE NOT CORRECT 
     &           LENGTH')
              ENDIF

            ENDIF

          ENDIF

        ENDDO

        CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK2)
        TIMCOM(7)=TIMCOM(7)+ZCLOCK2-ZCLOCK
      ENDIF

      RETURN
      END SUBROUTINE TRSTOM
