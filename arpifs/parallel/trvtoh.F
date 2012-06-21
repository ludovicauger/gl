      SUBROUTINE TRVTOH(KCPEC2,KCPEC2V,KPTRCV,KVMOD,KVMODPP,KUMVMO,
     &                  PSPVOR,PSPDIV,PSPT,
     &                  PSPVORG,PSPDIVG,PSPTG,KBUFLEN,KSIGN)

!**** *trvtoh * - Transposition of spectral coefficients
!                 from vertical columns for a subset of the
!                 spectral coefficients.
!                 This routine is needed during NMI computations 
!                 when vertical modes are distributed among PE's.


!     Purpose.
!     --------
!              Transpose data from SPXX arrays to SPxxG arrays.
!              The normal mode calculations require vertical
!              columns of SPT, SPVOR, and SPDIV.


!**   Interface.
!     ----------
!        *call* *TRVTOH(...)

!        Explicit arguments :
!        -------------------- 
!           KCPEC2,KCPEC2V   - dimensions
!           KPTRCV           - spectral colunm offset
!           KVMOD            - total number of vertical modes
!           KVMODPP          - number of vertical modes on this PE
!           KUMVMO           - number of vertical modes on each B-sets 
!           PSPVOR, PSPVORG  - Vorticity
!           PSPDIV, PSPDIVG  - Divergence
!           PSPT, PSPTG      - Temperature
!           KBUFLEN          - Communication buffer length

!           KSIGN  - = +1 FOR TRANSFORMS FROM NORMAL MODE
!                         SPACE TO PHYSICAL SPACE,
!                    = -1 FOR TRANSFORMS FROM PHYSICAL SPACE
!                         TO NORMAL MODE SPACE.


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
!        L. Isaksen : 96-05-05 More flexible vertical mode handling
!     ------------------------------------------------------------------



      USE YOMCT0   , ONLY : NPROCB
      USE YOMMP    , ONLY : NPRCIDS  ,MYSETB   ,NLAGB    ,MYSENDB  ,
     &            MYRECVB  ,MYSENDSETB,MYRECVSETB,NVMODIST
      USE YOMTAG   , ONLY : MTAGVH
      USE YOMMPI   , ONLY : MREALT
      USE YOMMPAUX , ONLY : TIMCOM
      USE YOMNMIA  , ONLY : NITNMI
      USE YOMCT3   , ONLY : NSTEP

      IMPLICIT LOGICAL (L)


      INTEGER,INTENT(IN) :: KPTRCV(NPROCB+1), KUMVMO(NPROCB)
      INTEGER,INTENT(IN) :: KCPEC2,KCPEC2V,KVMOD,KVMODPP,KBUFLEN,
     &                      KSIGN
! Fields are INput or OUTput depending on KSIGN
      REAL,INTENT(INOUT),DIMENSION(KCPEC2,KVMODPP) :: PSPVOR, PSPDIV,
     &                                                PSPT
      REAL,INTENT(INOUT),DIMENSION(KCPEC2V,KVMOD) ::  PSPVORG, PSPDIVG,
     &                                                PSPTG

      REAL ZCOMBUF(KBUFLEN)

      INTERFACE
#include "user_clock.h"
      END INTERFACE
!     ------------------------------------------------------------------

!*       1.    GATHER VERTICAL COLUMNS OF NORMAL MODE COEFFICIENTS
!              ---------------------------------------------------

      IF( KSIGN.EQ.+1 )THEN

!  Transpose data treated on local processor

        ITAG=MTAGVH+NITNMI+NSTEP
        IOFF=KPTRCV(MYSETB)-1
        DO JSP=1,KCPEC2V
          DO JLOC=1,KVMODPP
            IL=NVMODIST(JLOC,MYSETB)
            PSPVORG(JSP,IL)=PSPVOR(JSP+IOFF,JLOC)
            PSPDIVG(JSP,IL)=PSPDIV(JSP+IOFF,JLOC)
            PSPTG(JSP,IL)=PSPT(JSP+IOFF,JLOC)
          ENDDO
        ENDDO

!   Communicate with other processors

        CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK)

        DO JROC=1,NPROCB-1+NLAGB

!   copy data to be sent into communication buffer

          IF( JROC.LT.NPROCB )THEN

            ISEND=MYSENDB(JROC)
            ISENDSET=MYSENDSETB(JROC)
            IPOS=0
            DO JSP=KPTRCV(ISENDSET),KPTRCV(ISENDSET+1)-1
              DO JLOC=1,KVMODPP
                IPOS=IPOS+1
                ZCOMBUF(IPOS)=PSPVOR(JSP,JLOC)
                IPOS=IPOS+1
                ZCOMBUF(IPOS)=PSPDIV(JSP,JLOC)
                IPOS=IPOS+1
                ZCOMBUF(IPOS)=PSPT(JSP,JLOC)
              ENDDO
            ENDDO

            IF( IPOS.GT.0 )THEN
              IF( IPOS.GT.KBUFLEN ) CALL ABOR1(
     &          'TRVTOH: MESSAGE LONGER THAN KBUFLEN')
              CALL MPE_SEND(ZCOMBUF,IPOS,MREALT,NPRCIDS(ISEND),
     &                      ITAG,0,0,0,IERR)
              IF( IERR.LT.0 ) CALL ABOR1(' TRVTOH : ERROR IN MPE_SEND')
            ENDIF
          ENDIF

          IF( JROC.GT.NLAGB )THEN
            IRECV=MYRECVB(JROC-NLAGB)
            IRECVSET=MYRECVSETB(JROC-NLAGB)
            IF( KUMVMO(IRECVSET).GT.0.AND.KCPEC2V.GT.0 )THEN

!*   receive message (if not empty)

              CALL MPE_RECV(ZCOMBUF,KBUFLEN,MREALT,NPRCIDS(IRECV),
     &                      ITAG,0,0,0,ILRECV,IRECVD,ITAGR,IERR)
              IF( IERR.LT.0 ) CALL ABOR1(' TRVTOH : ERROR IN MPE_RECV')

!*   copy data from buffer into global vertical arrays

              IPOS=0
              DO JSP=1,KCPEC2V
                DO JNVMO=1,KUMVMO(IRECVSET)
                  IL=NVMODIST(JNVMO,IRECVSET)
                  IPOS=IPOS+1
                  PSPVORG(JSP,IL)=ZCOMBUF(IPOS)
                  IPOS=IPOS+1
                  PSPDIVG(JSP,IL)=ZCOMBUF(IPOS)
                  IPOS=IPOS+1
                  PSPTG(JSP,IL)=ZCOMBUF(IPOS)
                ENDDO
              ENDDO

              IF( ILRECV.NE.IPOS )THEN
                write(6,*) mysetb,' receiving ',ilrecv,'expected',ipos
                CALL ABOR1(
     &            'TRVTOH: RECEIVED MESSAGE NOT CORRECT LENGTH')
              ENDIF
            ENDIF

          ENDIF

        ENDDO

        CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK2)
        TIMCOM(12)=TIMCOM(12)+ZCLOCK2-ZCLOCK

!     ------------------------------------------------------------------


!*       2.   SCATTER VERTICAL COLUMNS OF NORMAL MODE COEFFICIENTS
!             ----------------------------------------------------


      ELSEIF( KSIGN.EQ.-1 )THEN

!  Transpose data treated on local processor

        ITAG=MTAGVH+100+NITNMI+NSTEP
        IOFF=KPTRCV(MYSETB)-1
        DO JSP=1,KCPEC2V
          DO JLOC=1,KVMODPP
            IL=NVMODIST(JLOC,MYSETB)
            PSPVOR(JSP+IOFF,JLOC)=PSPVORG(JSP,IL)
            PSPDIV(JSP+IOFF,JLOC)=PSPDIVG(JSP,IL)
            PSPT(JSP+IOFF,JLOC)=PSPTG(JSP,IL)
          ENDDO
        ENDDO

!   Communicate with other processors

        CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK)

        DO JROC=1,NPROCB-1+NLAGB

!   copy data to be sent into ZCOMBUF

          IF( JROC.LT.NPROCB )THEN

            ISEND=MYSENDB(JROC)
            ISENDSET=MYSENDSETB(JROC)

!   fill buffer

            IPOS=0
            DO JSP=1,KCPEC2V
              DO JNVMO=1,KUMVMO(ISENDSET)
                IL=NVMODIST(JNVMO,ISENDSET)
                IPOS=IPOS+1
                ZCOMBUF(IPOS)=PSPVORG(JSP,IL)
                IPOS=IPOS+1
                ZCOMBUF(IPOS)=PSPDIVG(JSP,IL)
                IPOS=IPOS+1
                ZCOMBUF(IPOS)=PSPTG(JSP,IL)
              ENDDO
            ENDDO

            IF( IPOS.GT.0 )THEN
              IF( IPOS.GT.KBUFLEN ) CALL ABOR1(
     &          'TRVTOH: MESSAGE LONGER THAN KBUFLEN')
              CALL MPE_SEND(ZCOMBUF,IPOS,MREALT,NPRCIDS(ISEND),
     &                      ITAG,0,0,0,IERR)
              IF( IERR.LT.0 ) CALL ABOR1(' TRVTOH : ERROR IN MPE_SEND')
            ENDIF
          ENDIF

          IF( JROC.GT.NLAGB )THEN

            IRECV=MYRECVB(JROC-NLAGB)
            IRECVSET=MYRECVSETB(JROC-NLAGB)
            INSFREC=KPTRCV(IRECVSET+1)-KPTRCV(IRECVSET)
            IF( KUMVMO(MYSETB).GT.0.AND.INSFREC.GT.0 )THEN

!*   receive message (if not empty)

              CALL MPE_RECV(ZCOMBUF,KBUFLEN,MREALT,NPRCIDS(IRECV),
     &                      ITAG,0,0,0,ILRECV,IRECVD,ITAGR,IERR)
              IF( IERR.LT.0 ) CALL ABOR1(' TRVTOH : ERROR IN MPE_RECV')

!*   copy data from buffer into global vertical arrays

              IPOS=0
              DO JSP=KPTRCV(IRECVSET),KPTRCV(IRECVSET+1)-1
                DO JL=1,KVMODPP
                  IPOS=IPOS+1
                  PSPVOR(JSP,JL)=ZCOMBUF(IPOS)
                  IPOS=IPOS+1
                  PSPDIV(JSP,JL)=ZCOMBUF(IPOS)
                  IPOS=IPOS+1
                  PSPT(JSP,JL)=ZCOMBUF(IPOS)
                ENDDO
              ENDDO

              IF( ILRECV.NE.IPOS )THEN
                CALL ABOR1(
     &            'TRVTOH: RECEIVED MESSAGE NOT CORRECT LENGTH')
              ENDIF
            ENDIF

          ENDIF

        ENDDO

        CALL USER_CLOCK(PELAPSED_TIME=ZCLOCK2)
        TIMCOM(13)=TIMCOM(13)+ZCLOCK2-ZCLOCK

!     ------------------------------------------------------------------

      ENDIF

      RETURN
      END SUBROUTINE TRVTOH
