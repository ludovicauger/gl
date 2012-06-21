      SUBROUTINE REPSEL(LDREMOVE,KOBTYP,KCDTYP,PLAT,PLON)

!**** SUBROUTINE REPSEL - REPORT SELECTION

!          D. VASILJEVIC     ECMWF          08/07/1991

!*    METHOD
!     ------

!        REPORTS ARE SLECTED ACCORDING TO OBS./CODE TYPE AND AREA FOR
!     FURTHER PROCESSING.

!*    EXTERNALS
!     ---------

!        CALL REPSEL(LDREMOVE,KOBTYP,KCDTYP,PLAR,PLON)
!     WHERE:
!           LDREMOVE = REMOVE/KEEP SWITCH
!           KOBTYP   = OBS. TYPE
!           KCDTYP   = CODE TYPE
!           PLAT     = OBS. LAT.
!           PLON     = OBS. LON.

!        REPSEL IS CALLED FROM

!**   EXTERNALS
!     ---------

!        NONE

!-----------------------------------------------------------------------


      USE YOMCOCTP , ONLY : NSYNOP   ,NSRSCD   ,NATSCD   ,NSHSCD   ,
     &            NABSCD   ,NSHRED   ,NATSHS   ,NAIREP   ,NAIRCD   ,
     &            NCODAR   ,NCOLBA   ,NAMDAR   ,NACARS   ,NSIMAI   ,
     &            NSATOB   ,NSTBCD   ,NSTB86   ,NSTB87   ,NSST     ,
     &            NDRIBU   ,
     &            NDRBCD   ,NBATHY   ,NTESAC   ,NDERS1   ,NTEMP    ,
     &            NLDTCD   ,NSHTCD   ,NTDROP   ,NROCOB   ,NROCSH   ,
     &            NMBTMP   ,NSIMTE   ,NPILOT   ,NLDPCD   ,NSHPCD   ,
     &            NWPPCD   ,NSATEM   ,NSTMCD   ,NSTOVS   ,NSTDWL   ,
     &            NSTTOV   ,NGTSTB   ,NGTST1   ,NGTST2   ,NGTHRB   ,
     &            NGTHR1   ,NGTHR2   ,NSSMI    ,NPAOB    ,NPABCD   ,
     &            NSCATT   ,NSCAT1   ,NSCAT2   ,NSCAT3   ,NRARAD   ,
     &            NRARA1
      USE YOMGLP   , ONLY : LSYNOP   ,LCD011   ,LCD014   ,LCD021   ,
     &            LCD022   ,LCD023   ,LCD024   ,LAIREP   ,LCD041   ,
     &            LCD141   ,LCD142   ,LCD144   ,LCD145   ,LCD241   ,
     &            LSATOB   ,LCD088   ,LCD089   ,LCD090   ,LCD188   ,
     &            LODRIBU  ,
     &            LCD063   ,LCD064   ,LCD165   ,LCD160   ,LTEMP    ,
     &            LCD035   ,LCD036   ,LCD037   ,LCD135   ,LCD137   ,
     &            LCD039   ,LCD040   ,LOPILOT  ,LCD032   ,LCD033   ,
     &            LCD034   ,LSATEM   ,LCD086   ,LCD186   ,LCD185   ,
     &            LCD184   ,LCD200   ,LCD201   ,LCD202   ,LCD210   ,
     &            LCD211   ,LCD212   ,LCD215   ,LOPAOB   ,LCD180   ,
     &            LSCATT   ,LCD008   ,LCD122   ,LCD210SC ,LRARAD   ,
     &            LCD001   ,OBNLAT   ,OBSLAT   ,OBWLON   ,OBELON   ,
     &            EXNLAT   ,EXSLAT   ,EXWLON   ,EXELON

#include "implic.h"

!        1.       REPORT SELECTION
!                 ----------------


!*          1.0   CHECK WAHT RUN

      ZOBNLAT = OBNLAT
      ZOBSLAT = OBSLAT
      ZOBWLON = OBWLON
      ZOBELON = OBELON
      ZEXNLAT = EXNLAT
      ZEXSLAT = EXSLAT
      ZEXWLON = EXWLON
      ZEXELON = EXELON

!*          1.1   REPORT SELECTION ACCORDNG TO OBS./CODE TYPE

      IF((KOBTYP.EQ.NSYNOP.AND..NOT.LSYNOP) .OR.
     &   (KOBTYP.EQ.NAIREP.AND..NOT.LAIREP) .OR.
     &   (KOBTYP.EQ.NSATOB.AND..NOT.LSATOB) .OR.
     &   (KOBTYP.EQ.NDRIBU.AND..NOT.LODRIBU).OR.
     &   (KOBTYP.EQ.NTEMP .AND..NOT.LTEMP ) .OR.
     &   (KOBTYP.EQ.NPILOT.AND..NOT.LOPILOT).OR.
     &   (KOBTYP.EQ.NSATEM.AND..NOT.LSATEM) .OR.
     &   (KOBTYP.EQ.NPAOB .AND..NOT.LOPAOB ).OR.
     &   (KOBTYP.EQ.NSCATT.AND..NOT.LSCATT) .OR.
     &   (KOBTYP.EQ.NRARAD.AND..NOT.LRARAD)     )     THEN
        IF(ZEXWLON.GT.0..AND.ZEXELON.LT.0.)             THEN
          IF((PLAT.LE.ZEXNLAT.AND.PLAT.GE.ZEXSLAT).AND.
     &     (PLON.GE.ZEXWLON.OR .PLON.LE.ZEXELON)     )  GO TO 130
        ELSE
          IF((PLAT.LE.ZEXNLAT.AND.PLAT.GE.ZEXSLAT).AND.
     &     (PLON.GE.ZEXWLON.AND.PLON.LE.ZEXELON)     )  GO TO 130
        ENDIF
      ENDIF

      IF(KOBTYP.EQ.NSYNOP)      THEN
        IF((KCDTYP.EQ.NSRSCD.AND..NOT.LCD011).OR.
     &   (KCDTYP.EQ.NATSCD.AND..NOT.LCD014).OR.
     &   (KCDTYP.EQ.NSHSCD.AND..NOT.LCD021).OR.
     &   (KCDTYP.EQ.NABSCD.AND..NOT.LCD022).OR.
     &   (KCDTYP.EQ.NSHRED.AND..NOT.LCD023).OR.
     &   (KCDTYP.EQ.NATSHS.AND..NOT.LCD024)    )       THEN
          IF(ZEXWLON.GT.0..AND.ZEXELON.LT.0.)                THEN
            IF((PLAT.LE.ZEXNLAT.AND.PLAT.GE.ZEXSLAT).AND.
     &       (PLON.GE.ZEXWLON.OR .PLON.LE.ZEXELON)     ) GO TO 130
          ELSE
            IF((PLAT.LE.ZEXNLAT.AND.PLAT.GE.ZEXSLAT).AND.
     &       (PLON.GE.ZEXWLON.AND.PLON.LE.ZEXELON)     ) GO TO 130
          ENDIF
        ENDIF
      ENDIF

      IF(KOBTYP.EQ.NAIREP)      THEN
        IF((KCDTYP.EQ.NAIRCD.AND..NOT.LCD141).OR.
     &   (KCDTYP.EQ.NCODAR.AND..NOT.LCD041).OR.
     &   (KCDTYP.EQ.NCOLBA.AND..NOT.LCD241).OR.
     &   (KCDTYP.EQ.NAMDAR.AND..NOT.LCD144).OR.
     &   (KCDTYP.EQ.NACARS.AND..NOT.LCD145).OR.
     &   (KCDTYP.EQ.NSIMAI.AND..NOT.LCD142)    )       THEN
          IF(ZEXWLON.GT.0..AND.ZEXELON.LT.0.)                THEN
            IF((PLAT.LE.ZEXNLAT.AND.PLAT.GE.ZEXSLAT).AND.
     &       (PLON.GE.ZEXWLON.OR .PLON.LE.ZEXELON)     ) GO TO 130
          ELSE
            IF((PLAT.LE.ZEXNLAT.AND.PLAT.GE.ZEXSLAT).AND.
     &       (PLON.GE.ZEXWLON.AND.PLON.LE.ZEXELON)     ) GO TO 130
          ENDIF
        ENDIF
      ENDIF

      IF(KOBTYP.EQ.NSATOB)      THEN
        IF((KCDTYP.EQ.NSTBCD.AND..NOT.LCD088).OR.
     &   (KCDTYP.EQ.NSTB86.AND..NOT.LCD089).OR. 
     &   (KCDTYP.EQ.NSST  .AND..NOT.LCD188).OR.
     &   (KCDTYP.EQ.NSTB87.AND..NOT.LCD090)    )       THEN
          IF(ZEXWLON.GT.0..AND.ZEXELON.LT.0.)              THEN
            IF((PLAT.LE.ZEXNLAT.AND.PLAT.GE.ZEXSLAT).AND.
     &       (PLON.GE.ZEXWLON.OR .PLON.LE.ZEXELON)     ) GO TO 130
          ELSE
            IF((PLAT.LE.ZEXNLAT.AND.PLAT.GE.ZEXSLAT).AND.
     &       (PLON.GE.ZEXWLON.AND.PLON.LE.ZEXELON)     ) GO TO 130
          ENDIF
        ENDIF
      ENDIF

      IF((KCDTYP.EQ.NDRBCD.AND..NOT.LCD165).OR.
     &   (KCDTYP.EQ.NBATHY.AND..NOT.LCD063).OR.
     &   (KCDTYP.EQ.NTESAC.AND..NOT.LCD064).OR.
     &   (KCDTYP.EQ.NDERS1.AND..NOT.LCD160)    )       THEN
        IF(ZEXWLON.GT.0..AND.ZEXELON.LT.0.)              THEN
          IF((PLAT.LE.ZEXNLAT.AND.PLAT.GE.ZEXSLAT).AND.
     &     (PLON.GE.ZEXWLON.OR .PLON.LE.ZEXELON)     )   GO TO 130
        ELSE
          IF((PLAT.LE.ZEXNLAT.AND.PLAT.GE.ZEXSLAT).AND.
     &     (PLON.GE.ZEXWLON.AND.PLON.LE.ZEXELON)     )   GO TO 130
        ENDIF
      ENDIF

      IF(KOBTYP.EQ.NTEMP )      THEN
        IF((KCDTYP.EQ.NLDTCD.AND..NOT.LCD035).OR.
     &   (KCDTYP.EQ.NSHTCD.AND..NOT.LCD036).OR.
     &   (KCDTYP.EQ.NTDROP.AND..NOT.LCD135).OR.
     &   (KCDTYP.EQ.NROCOB.AND..NOT.LCD039).OR.
     &   (KCDTYP.EQ.NROCSH.AND..NOT.LCD040).OR.
     &   (KCDTYP.EQ.NMBTMP.AND..NOT.LCD037).OR.
     &   (KCDTYP.EQ.NSIMTE.AND..NOT.LCD137)    )      THEN
          IF(ZEXWLON.GT.0..AND.ZEXELON.LT.0.)                THEN
            IF((PLAT.LE.ZEXNLAT.AND.PLAT.GE.ZEXSLAT).AND.
     &       (PLON.GE.ZEXWLON.OR .PLON.LE.ZEXELON)     ) GO TO 130
          ELSE
            IF((PLAT.LE.ZEXNLAT.AND.PLAT.GE.ZEXSLAT).AND.
     &       (PLON.GE.ZEXWLON.AND.PLON.LE.ZEXELON)     ) GO TO 130
          ENDIF
        ENDIF
      ENDIF

      IF(KOBTYP.EQ.NPILOT)      THEN
        IF((KCDTYP.EQ.NLDPCD.AND..NOT.LCD032).OR.
     &   (KCDTYP.EQ.NSHPCD.AND..NOT.LCD033).OR.
     &   (KCDTYP.EQ.NWPPCD.AND..NOT.LCD034)    )      THEN
          IF(ZEXWLON.GT.0..AND.ZEXELON.LT.0.)                THEN
            IF((PLAT.LE.ZEXNLAT.AND.PLAT.GE.ZEXSLAT).AND.
     &       (PLON.GE.ZEXWLON.OR .PLON.LE.ZEXELON)     ) GO TO 130
          ELSE
            IF((PLAT.LE.ZEXNLAT.AND.PLAT.GE.ZEXSLAT).AND.
     &       (PLON.GE.ZEXWLON.AND.PLON.LE.ZEXELON)     ) GO TO 130
          ENDIF
        ENDIF
      ENDIF

      IF(KOBTYP.EQ.NSATEM)      THEN
        IF((KCDTYP.EQ.NSTMCD.AND..NOT.LCD086).OR.
     &   (KCDTYP.EQ.NSTOVS.AND..NOT.LCD186).OR.
     &   (KCDTYP.EQ.NSTDWL.AND..NOT.LCD185).OR.
     &   (KCDTYP.EQ.NSTTOV.AND..NOT.LCD184).OR.
     &   (KCDTYP.EQ.NGTSTB.AND..NOT.LCD200).OR.
     &   (KCDTYP.EQ.NGTST1.AND..NOT.LCD201).OR.
     &   (KCDTYP.EQ.NGTST2.AND..NOT.LCD202).OR.
     &   (KCDTYP.EQ.NGTHRB.AND..NOT.LCD210).OR.
     &   (KCDTYP.EQ.NGTHR1.AND..NOT.LCD211).OR.
     &   (KCDTYP.EQ.NGTHR2.AND..NOT.LCD212).OR.
     &   (KCDTYP.EQ.NSSMI .AND..NOT.LCD215)    )       THEN
          IF(ZEXWLON.GT.0..AND.ZEXELON.LT.0.)              THEN
            IF((PLAT.LE.ZEXNLAT.AND.PLAT.GE.ZEXSLAT).AND.
     &       (PLON.GE.ZEXWLON.OR .PLON.LE.ZEXELON)     ) GO TO 130
          ELSE
            IF((PLAT.LE.ZEXNLAT.AND.PLAT.GE.ZEXSLAT).AND.
     &       (PLON.GE.ZEXWLON.AND.PLON.LE.ZEXELON)     ) GO TO 130
          ENDIF
        ENDIF
      ENDIF

      IF(KOBTYP.EQ.NPAOB )      THEN
        IF( KCDTYP.EQ.NPABCD.AND..NOT.LCD180     )      THEN
          IF(ZEXWLON.GT.0..AND.ZEXELON.LT.0.)             THEN
            IF((PLAT.LE.ZEXNLAT.AND.PLAT.GE.ZEXSLAT).AND.
     &       (PLON.GE.ZEXWLON.OR .PLON.LE.ZEXELON)     ) GO TO 130
          ELSE
            IF((PLAT.LE.ZEXNLAT.AND.PLAT.GE.ZEXSLAT).AND.
     &       (PLON.GE.ZEXWLON.AND.PLON.LE.ZEXELON)     ) GO TO 130
          ENDIF
        ENDIF
      ENDIF

      IF(KOBTYP.EQ.NSCATT)      THEN
        IF((KCDTYP.EQ.NSCAT1.AND..NOT.LCD008  ).OR.
     &   (KCDTYP.EQ.NSCAT2.AND..NOT.LCD122  ).OR.
     &   (KCDTYP.EQ.NSCAT3.AND..NOT.LCD210SC)    )    THEN
          IF(ZEXWLON.GT.0..AND.ZEXELON.LT.0.)             THEN
            IF((PLAT.LE.ZEXNLAT.AND.PLAT.GE.ZEXSLAT).AND.
     &       (PLON.GE.ZEXWLON.OR .PLON.LE.ZEXELON)     ) GO TO 130
          ELSE
            IF((PLAT.LE.ZEXNLAT.AND.PLAT.GE.ZEXSLAT).AND.
     &       (PLON.GE.ZEXWLON.AND.PLON.LE.ZEXELON)     ) GO TO 130
          ENDIF
        ENDIF
      ENDIF

      IF(KOBTYP.EQ.NRARAD)      THEN
        IF( KCDTYP.EQ.NRARA1.AND..NOT.LCD001     )      THEN
          IF(ZEXWLON.GT.0..AND.ZEXELON.LT.0.)             THEN
            IF((PLAT.LE.ZEXNLAT.AND.PLAT.GE.ZEXSLAT).AND.
     &       (PLON.GE.ZEXWLON.OR .PLON.LE.ZEXELON)     ) GO TO 130
          ELSE
            IF((PLAT.LE.ZEXNLAT.AND.PLAT.GE.ZEXSLAT).AND.
     &       (PLON.GE.ZEXWLON.AND.PLON.LE.ZEXELON)     ) GO TO 130
          ENDIF
        ENDIF
      ENDIF

!*          1.2   REPORT SELECTION ACCORDING TO AREA

      IF(PLAT  .LT.ZOBSLAT)                                  GO TO 130
      IF(PLAT  .GT.ZOBNLAT)                                  GO TO 130
      IF(ZOBWLON.LT.ZOBELON)       THEN
        IF(PLON  .LT.ZOBWLON. OR.PLON  .GT.ZOBELON)         GO TO 130
      ELSE
        IF(PLON  .LT.ZOBWLON.AND.PLON  .GT.ZOBELON)         GO TO 130
      ENDIF
      GO TO 140

!*          1.3   REMOVE NOT WANTED REPORT

 130  CONTINUE
      LDREMOVE = .TRUE.
      GO TO 2

!*          1.4   KEEP OBS.

 140  CONTINUE
      LDREMOVE = .FALSE.
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

 2    CONTINUE
      RETURN
      END SUBROUTINE REPSEL

