      SUBROUTINE TRMTOV(KCPEC2,KCPEC2V,KPTRCV,PSPVOR,PSPDIV,PSPT,PSPSP,
     &                  PSPVORG,PSPDIVG,PSPTG,PSPSPG,KBUFLEN,KSIGN,
     &                  KMODE)

!**** *trmtov * - Transposition of spectral coefficients
!                 to vertical columns for a subset of the
!                 spectral coefficients.
!                 This routine is needed during NMI computations 
!                 when vertical modes are distributed among PE's.

!     Purpose.
!     --------
!              Transpose data from SPXX arrays to SPxxG arrays.
!              The normal mode calculations require vertical
!              columns of SPT, SPVOR, SPDIV, and possibly SPSP.


!**   Interface.
!     ----------
!        *call* *TRMTOV(...)*

!        Explicit arguments :  KCPEC2,KCPEC2V   - dimensions
!        --------------------  KPTRCV           - spectral column offset
!                              PSPVOR, PSPVORG  - Vorticity
!                              PSPDIV, PSPDIVG  - Divergence
!                              PSPT, PSPTG      - Temperature
!                              PSPSP, PSPSPG    - ln(surface pressure)
!                              KBUFLEN     - communication buffer length

!                              KSIGN  - = +1 FOR TRANSFORMS FROM NORMAL MODE
!                                            SPACE TO PHYSICAL SPACE,
!                                       = -1 FOR TRANSFORMS FROM PHYSICAL SPACE
!                                            TO NORMAL MODE SPACE.
!                              If KMODE=1 PSPSP, PSPSPG are not needed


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
!        Original: 95-10-01 
!     ------------------------------------------------------------------



      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG
      USE YOMCT0   , ONLY : NPROCB
      USE YOMMP    , ONLY : NPRCIDS  ,MYSETB   ,NLAGB    ,NUMLL    ,
     &            NPTRLL   ,MYLEVS   ,MYSENDB  ,MYRECVB  ,MYSENDSETB,
     &            MYRECVSETB,NPSURF   ,NPSP
      USE YOMTAG   , ONLY : MTAGMV
      USE YOMMPI   , ONLY : MREALT
      USE YOMMPAUX , ONLY : TIMCOM
      USE YOMCT3   , ONLY : NSTEP
      USE YOMNMIA  , ONLY : NITNMI

      IMPLICIT LOGICAL (L)

      INTERFACE
#include "user_clock.h"
      END INTERFACE

      INTEGER,INTENT(IN) :: KCPEC2,KCPEC2V,KBUFLEN,KSIGN,KMODE
      INTEGER,INTENT(IN) :: KPTRCV(NPROCB+1)
! Fields are INput or OUTput depending on KSIGN
      REAL,INTENT(INOUT),DIMENSION(NFLEVL,KCPEC2) ::  PSPVOR, PSPDIV,
     &                                                PSPT
      REAL,INTENT(INOUT),DIMENSION(KCPEC2) ::         PSPSP
      REAL,INTENT(INOUT),DIMENSION(NFLEVG,KCPEC2V) :: PSPVORG, PSPDIVG,
     &                                                PSPTG
      REAL,INTENT(INOUT),DIMENSION(KCPEC2V) ::        PSPSPG

      REAL ZCOMBUF(KBUFLEN)

!     ------------------------------------------------------------------

!*       1.    TRANSFORM TO NORMAL MODE SPACE
!              ------------------------------

      IF( KSIGN.EQ.-1 )THEN

!  Transpose data treated on local processor

        ITAG=MTAGMV+NITNMI+NSTEP
        IOFF=KPTRCV(MYSETB)-1
        DO JSP=1,KCPEC2V
          DO JLOC=1,NFLEVL
            IL=MYLEVS(JLOC)
            PSPVORG(IL,JSP)=PSPVOR(JLOC,JSP+IOFF)
            PSPDIVG(IL,JSP)=PSPDIV(JLOC,JSP+IOFF)
            PSPTG(IL,JSP)=PSPT(JLOC,JSP+IOFF)
          ENDDO
        ENDDO
        IF( NPSP.EQ.1.AND.KMODE.NE.1 )THEN
          DO JSP=1,KCPEC2V
            PSPSPG(JSP)=PSPSP(JSP+IOFF)
          ENDDO
        ENDIF

!   Communicate with other processors

        CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK)

        DO JROC=1,NPROCB-1+NLAGB

!    copy data to be sent into communication buffer

          IF( JROC.LT.NPROCB )THEN

            ISEND=MYSENDB(JROC)
            ISENDSET=MYSENDSETB(JROC)

            IPOS=0
            DO JSP=KPTRCV(ISENDSET),KPTRCV(ISENDSET+1)-1
              DO JLOC=1,NFLEVL
                IPOS=IPOS+1
                ZCOMBUF(IPOS)=PSPVOR(JLOC,JSP)
                IPOS=IPOS+1
                ZCOMBUF(IPOS)=PSPDIV(JLOC,JSP)
                IPOS=IPOS+1
                ZCOMBUF(IPOS)=PSPT(JLOC,JSP)
              ENDDO
            ENDDO

            IF( NPSP.EQ.1.AND.KMODE.NE.1 )THEN
              DO JSP=KPTRCV(ISENDSET),KPTRCV(ISENDSET+1)-1
                IPOS=IPOS+1
                ZCOMBUF(IPOS)=PSPSP(JSP)
              ENDDO
            ENDIF

            IF( IPOS.GT.0 )THEN
              IF( IPOS.GT.KBUFLEN ) CALL ABOR1(
     &          'TRMTOV: MESSAGE LONGER THAN KBUFLEN')
              CALL MPE_SEND(ZCOMBUF,IPOS,MREALT,NPRCIDS(ISEND),
     &                      ITAG,0,0,0,IERR)
              IF (IERR.LT.0) CALL ABOR1(' TRMTOV : ERROR IN MPE_SEND')
            ENDIF
          ENDIF

          IF( JROC.GT.NLAGB )THEN

            IRECV=MYRECVB(JROC-NLAGB)
            IRECVSET=MYRECVSETB(JROC-NLAGB)
            IF( KPTRCV(MYSETB).LT.KPTRCV(MYSETB+1) )THEN

!*            receive message (if not empty)

              CALL MPE_RECV(ZCOMBUF,KBUFLEN,MREALT,NPRCIDS(IRECV),
     &                      ITAG,0,0,0,ILRECV,IRECVD,ITAGR,IERR)
              IF( IERR.LT.0 ) CALL ABOR1(' TRMTOV : ERROR IN MPE_RECV')

!*             copy data from buffer into global vertical arrays

              IPOS=0
              DO JSP=1,KCPEC2V
                DO JL=NPTRLL(IRECVSET),NPTRLL(IRECVSET+1)-1
                  IPOS=IPOS+1
                  PSPVORG(JL,JSP)=ZCOMBUF(IPOS)
                  IPOS=IPOS+1
                  PSPDIVG(JL,JSP)=ZCOMBUF(IPOS)
                  IPOS=IPOS+1
                  PSPTG(JL,JSP)=ZCOMBUF(IPOS)
                ENDDO
              ENDDO

              IF( NPSURF(IRECVSET).EQ.1.AND.KMODE.NE.1 )THEN
                DO JSP=1,KCPEC2V
                  IPOS=IPOS+1
                  PSPSPG(JSP)=ZCOMBUF(IPOS)
                ENDDO
              ENDIF

              IF( ILRECV.NE.IPOS )THEN
                WRITE(6,*) MYSETB,' receiving ',ILRECV,'expected',IPOS
                CALL ABOR1(
     &            'TRMTOV: RECEIVED MESSAGE NOT CORRECT LENGTH')
              ENDIF
            ENDIF

          ENDIF

        ENDDO

        CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK2)
        TIMCOM(10)=TIMCOM(10)+ZCLOCK2-ZCLOCK


!     ------------------------------------------------------------------

!*       2.   TRANSFORM TO PHYSICAL SPACE
!             ---------------------------


      ELSEIF( KSIGN.EQ.+1 )THEN


!  Transpose data treated on local processor

        ITAG=MTAGMV+100+NITNMI+NSTEP
        IOFF=KPTRCV(MYSETB)-1
        DO JSP=1,KCPEC2V
          DO JLOC=1,NFLEVL
            IL=MYLEVS(JLOC)
            PSPVOR(JLOC,JSP+IOFF)=PSPVORG(IL,JSP)
            PSPDIV(JLOC,JSP+IOFF)=PSPDIVG(IL,JSP)
            PSPT(JLOC,JSP+IOFF)=PSPTG(IL,JSP)
          ENDDO
        ENDDO
        IF( NPSP.EQ.1.AND.KMODE.NE.1 )THEN
          DO JSP=1,KCPEC2V
            PSPSP(JSP+IOFF)=PSPSPG(JSP)
          ENDDO
        ENDIF

!   Communicate with other processors

        CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK)

        DO JROC=1,NPROCB-1+NLAGB

!    copy data to be sent into communication buffer

          IF( JROC.LT.NPROCB )THEN

            ISEND=MYSENDB(JROC)
            ISENDSET=MYSENDSETB(JROC)

            IPOS=0
            DO JSP=1,KCPEC2V
              DO JL=NPTRLL(ISENDSET),NPTRLL(ISENDSET+1)-1
                IPOS=IPOS+1
                ZCOMBUF(IPOS)=PSPVORG(JL,JSP)
                IPOS=IPOS+1
                ZCOMBUF(IPOS)=PSPDIVG(JL,JSP)
                IPOS=IPOS+1
                ZCOMBUF(IPOS)=PSPTG(JL,JSP)
              ENDDO
            ENDDO

            IF( NPSURF(ISENDSET).EQ.1.AND.KMODE.NE.1 )THEN
              DO JSP=1,KCPEC2V
                IPOS=IPOS+1
                ZCOMBUF(IPOS)=PSPSPG(JSP)
              ENDDO
            ENDIF

            IF( IPOS.GT.0 )THEN
              IF( IPOS.GT.KBUFLEN ) CALL ABOR1(
     &          'TRMTOV: MESSAGE LONGER THAN KBUFLEN')
              CALL MPE_SEND(ZCOMBUF,IPOS,MREALT,NPRCIDS(ISEND),
     &                      ITAG,0,0,0,IERR)
              IF( IERR.LT.0 ) CALL ABOR1(' TRMTOV : ERROR IN MPE_SEND')
            ENDIF
          ENDIF

          IF( JROC.GT.NLAGB )THEN

            IRECV=MYRECVB(JROC-NLAGB)
            IRECVSET=MYRECVSETB(JROC-NLAGB)
            INSFREC=KPTRCV(IRECVSET+1)-KPTRCV(IRECVSET)
            IF( (NUMLL(MYSETB).GT.0.OR.NPSP.EQ.1).AND.INSFREC.GT.0) THEN

!*            receive message (if not empty)

              CALL MPE_RECV(ZCOMBUF,KBUFLEN,MREALT,NPRCIDS(IRECV),
     &                      ITAG,0,0,0,ILRECV,IRECVD,ITAGR,IERR)
              IF( IERR.LT.0 ) CALL ABOR1(' TRMTOV : ERROR IN MPE_RECV')

!*            copy data from buffer into global vertical arrays

              IPOS=0
              DO JSP=KPTRCV(IRECVSET),KPTRCV(IRECVSET+1)-1
                DO JL=1,NFLEVL
                  IPOS=IPOS+1
                  PSPVOR(JL,JSP)=ZCOMBUF(IPOS)
                  IPOS=IPOS+1
                  PSPDIV(JL,JSP)=ZCOMBUF(IPOS)
                  IPOS=IPOS+1
                  PSPT(JL,JSP)=ZCOMBUF(IPOS)
                ENDDO
              ENDDO

              IF( NPSP.EQ.1.AND.KMODE.NE.1 )THEN
                DO JSP=KPTRCV(IRECVSET),KPTRCV(IRECVSET+1)-1
                  IPOS=IPOS+1
                  PSPSP(JSP)=ZCOMBUF(IPOS)
                ENDDO
              ENDIF

              IF( ILRECV.NE.IPOS )THEN
                WRITE(6,*) MYSETB,' receiving ',ILRECV,'expected',IPOS
                CALL ABOR1(
     &            'TRMTOV: RECEIVED MESSAGE NOT CORRECT LENGTH')
              ENDIF
            ENDIF

          ENDIF

        ENDDO

        CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK2)
        TIMCOM(11)=TIMCOM(11)+ZCLOCK2-ZCLOCK

!     ------------------------------------------------------------------

      ENDIF

      RETURN
      END SUBROUTINE TRMTOV
