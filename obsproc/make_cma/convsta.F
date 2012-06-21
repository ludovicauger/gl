      SUBROUTINE CONVSTA(KCOIN ,KCOFAIL ,
     &                   KCVLIN,KCVLFAIL,
     &                   KCCIN ,KCCFAIL  )

!**** SUBROUTINE CONVSTA - CMA CONVERGENCE TEST STATISTICS PRINT OUT

!        D.VASILJEVIC     ECMWF     1/7/94

!     PURPOSE
!     -------

!        CMA CONVERGENCE TEST STATISTICS

!**   INTERFACE
!     ---------

!        CALL CONVSTA(KCOIN ,KCOFAIL ,
!                     KCVLIN,KCVLFAIL,
!                     KCCIN ,KCCFAIL  )
!     WHERE:
!           KCOIN    =
!           KCOFAIL  =
!           KCVLIN   =
!           KCVLFAIL =
!           KCCIN    =
!           KCCFAIL  =

!        CONVSTA IS CALLED BY TOOLS

!     METHOD
!     ------

!        STATISTICS ARRAYS ARE PRESENTED IN A PRINT OUT FORM.

!     EXTERNALS
!     ---------

!        CMOCTMAP - OBS./CODE TYPE MAPPING
!        ENDRUN   - ABORT

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXUPD   ,NMXOTP   ,NMXTOCH  ,NUSDUPD
      USE YOMNUMC  , ONLY : RMDI
      USE YOMCOCTP , ONLY : NSATEM
      USE YOMVNMB  , ONLY : NOVARIB  ,NVNUMB
      USE YOMLVLY  , ONLY : NMXSTLV  ,STPRELV
      USE YOMLIM   , ONLY : RCONLIM
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      INTEGER
     & KCOIN   (NMXUPD,NMXOTP                  )
     & ,KCOFAIL (NMXUPD,NMXOTP                  )
     & ,KCVLIN  (NMXUPD,NMXOTP  ,NOVARIB,NMXSTLV)
     & ,KCVLFAIL(NMXUPD,NMXOTP  ,NOVARIB,NMXSTLV)
     & ,KCCIN   (NMXUPD,                 NMXTOCH)
     & ,KCCFAIL (NMXUPD,                 NMXTOCH)

!-----------------------------------------------------------------------


!        0.             CHECK ACTION  
!                       ------------ 

!*
!-----------------------------------------------------------------------

!        1.             PRINT STATISTICS OF CMA CONVERGENCE TEST
!                       ----------------------------------------

      WRITE(NOUT,'('' '')')
      WRITE(NOUT,'('' ****** CONVERGENCE STATISTICS *****'')')

!*          1.0         LOOP OVER UPDATES

      DO JUPD = 1 , NUSDUPD
        WRITE(NOUT,'('' '')')
        WRITE(NOUT,'('' ********************************'')')
        WRITE(NOUT,'('' ********************************'')')
        WRITE(NOUT,'('' '')')
        WRITE(NOUT,'('' UPDATE NO:'',I3)') JUPD

!*          1.1         LOOP OVER CMA OBS. TYPES SQ. NO.

        DO JOT = 1 , NMXOTP
          CALL CMOCTMAP('SQTOCODE',NOUT,IOBTYP,ICDTYP,JOT,1)
          WRITE(NOUT,'('' '')')
          WRITE(NOUT,'('' ********************************'')')
          WRITE(NOUT,'('' '')')
          WRITE(NOUT,'('' OBS. TYPE:'',I3)') IOBTYP
          WRITE(NOUT,'('' '')')
          WRITE(NOUT,'('' NO. OF PROCESSED REPORTS:'',I10)')
     &     KCOIN  (JUPD,JOT)
          WRITE(NOUT,'('' NO. OF FAILED REPORTS   :'',I10)')
     &     KCOFAIL(JUPD,JOT)

!*          1.1.1       LOOP OVER VARIABLE NO.s/STANDARD LEVELS

          DO JVA = 1 , NOVARIB
            IF(NVNUMB(JVA).NE.NVNUMB(50))            THEN
              DO JLECH = 1 , NMXSTLV
                IF(KCVLIN  (JUPD,JOT,JVA,JLECH).NE.0)    THEN
                  WRITE(NOUT,'('' VAR. NO.:'',I3)')   NVNUMB(JVA)

                  DO JLE = 1 , NMXSTLV
                    IF(KCVLIN  (JUPD,JOT,JVA,JLE).NE.0)   THEN
                      ZTPRE    = STPRELV (JLE  )
                      IF(JLE.EQ.1)                          THEN
                        ZBPRE = RMDI
                      ELSE
                        ZBPRE = STPRELV (JLE-1)
                      ENDIF
                      WRITE(NOUT,'('' FOR LAYER:'',F10.2,''/'',F10.2,
     &                 '' PROCESSED:'',I6,
     &                 '' FAILED   :'',I6 )')
     &                 ZBPRE,ZTPRE,
     &                 KCVLIN  (JUPD,JOT,JVA,JLE),
     &                 KCVLFAIL(JUPD,JOT,JVA,JLE)
                    ENDIF
                  ENDDO
                  GO TO 112
                ENDIF
              ENDDO
            ELSE
              IF(IOBTYP.EQ.NSATEM)                THEN
                DO JCHCH = 1 ,  NMXTOCH
                  IF(KCCIN   (JUPD,JCHCH).NE.0)            THEN
                    WRITE(NOUT,'('' VAR. NO.:'',I3)')   NVNUMB(JVA)
                    DO JCH = 1 ,  NMXTOCH
                      IF(KCCIN   (JUPD,JCH).NE.0)              THEN
                        WRITE(NOUT,'('' CHANNEL NO.:'',I3,
     &                   '' PROCESSED:'',I6,
     &                   '' FAILED   :'',I6)')
     &                   JCH,
     &                   KCCIN  (JUPD,JCH),
     &                   KCCFAIL(JUPD,JCH)
                      ENDIF
                    ENDDO
                    GO TO 112
                  ENDIF
                ENDDO
              ENDIF
            ENDIF

!*          1.1.2       CLOSE VARAIBLE NO. LOOP

  112       continue
          ENDDO
          WRITE(NOUT,'('' '')')
          WRITE(NOUT,'('' ********************************'')')

!*          1.2         CLOSE OBS. TYPE LOOP

        ENDDO

!*          1.3         CLOSE UPDATE LOOP

      ENDDO

!*          1.4         END

      WRITE(NOUT,'('' '')')
      WRITE(NOUT,'('' **************************************'')')
      WRITE(NOUT,'('' **************************************'')')
      WRITE(NOUT,'('' '')')
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE CONVSTA
