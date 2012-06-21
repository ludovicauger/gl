      SUBROUTINE SUFPIOS


      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMDIM   , ONLY : NFPPHYB  ,NFPDYNB
      USE YOMFPIOS , ONLY : CIOFPR   ,CIOFPW   ,CIOFPD   ,CIOFPP   ,
     &            CIOFPA   ,NIOFPR   ,NBLIOFPR ,NIOBFFPR ,NPCKFFPR ,
     &            NEXPBFPR ,NIOFPW   ,NBLIOFPW ,NIOBFFPW ,NPCKFFPW ,
     &            NEXPBFPW ,NIOFPD   ,NBLIOFPD ,NIOBFFPD ,NPCKFFPD ,
     &            NEXPBFPD ,NIOFPP   ,NBLIOFPP ,NIOBFFPP ,NPCKFFPP ,
     &            NEXPBFPP ,NIOFPA   ,NBLIOFPA ,NIOBFFPA ,NPCKFFPA ,
     &            NEXPBFPA ,NFPXFLD  ,LIOFPR   ,LIOFPW   ,LIOFPD   ,
     &            LIOFPP   ,LIOFPA
      USE YOMFPIOE , ONLY : LIOFP2   ,NIOFP2   ,NPCKFFP2 ,NEXPBFP2 ,
     &            CIOFP2   ,NBLIOFP2 ,NIOBFFP2 ,LIOFPEZO ,NIOFPE   ,
     &            NPCKFFPE ,NEXPBFPE ,CIOFPE   ,NBLIOFPE ,NIOBFFPE ,
     &            NIOFPED  ,NIOFPEP  ,NBLIOEDFP,NBLIOEPFP,CIOFPEP  ,
     &            CIOFPED  ,NIOBFFPEP,NIOBFFPED
      USE YOMFPSC2 , ONLY : NFPROMAL ,NFPTBSRL
      USE YOMRFPDS , ONLY : NRFPOS
      USE YOMWFPDS , ONLY : NWFPOS
      USE YOMAFPDS , ONLY : NAFPOS
      USE YOMRFPB  , ONLY : NLENRFPBL,NSTARFPB
      USE YOMWFPB  , ONLY : NLENWFPBL,NSTAWFPB
      USE YOMDFPB  , ONLY : NLENDFPBL,NSTADFPB
      USE YOMPFPB  , ONLY : NLENPFPBL,NSTAPFPB
      USE YOMAFPB  , ONLY : NLENAFPBL,NSTAAFPB
      USE YOMFPG   , ONLY : NFPRGPL  ,LFPEZO
      USE YOMFPEZO , ONLY : NFPROMEL ,NFPEL    ,NFPEBLKS ,NSTAFPAUX ,
     &          NLENAUXFPBL,NSTAEFPB ,NLENEFPBL,NSTAEDFPB,NLENEDFPBL,
     &            NSTAEPFPB,NLENEPFPBL
      USE PTRFPB2  , ONLY : NFPVT0

#ifdef DOC

!**** *SUFPIOS* - SET UP FULLPOS I/O SCHEME

!     Purpose.   TO SET UP COMMMON BLOCK YOMFPIOS WHICH CONTAINS   -
!     --------   PARAMETERS FOR USING THE MIO PACKAGE ON WORK
!                FILES. OPENS WORK FILES.
!                SET UP CONTROL ARRAYS AND LENGHTS OF BUFFERS
!                IF NO WORKFILES

!**   Interface.
!     ----------
!        *CALL* *SUFPIOS*

!        Explicit arguments :  None.
!        --------------------

!        Implicit arguments :
!        --------------------
!         See modules above.

!     Method.
!     -------

!     Externals.
!     ----------
!       SUFPSC2B.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentaion of the MIO package

!     Author.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     Modifications.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 95-11-08 R. El Khatib (NFPXFLD moved to YOMFPIOS)
!        Modified : 95-11-08 R. El Khatib (Cray switch)
!        Modified by K. YESSAD (MARCH 1997): parallelisation of FULL-POS.
!        Modified : 98-09-09 G. Radnoti (I/O scheme for EZONE)
!        R. El Khatib : 98-10-08 New purpose for SUFPSC2B
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
#include "namfpios.h"
!     ------------------------------------------------------------------


!*       1.    I/O PARAMETERS UNDER USER CONTROL.
!              ----------------------------------

!*       1.1   SET DEFAULT VALUES

      NFPXFLD=MAX(NFPDYNB,NFPPHYB)

      LIOFPR=.FALSE.
      CIOFPR='miofpaux'
      NPCKFFPR=1
      NEXPBFPR=6

      LIOFPW=.FALSE.
      CIOFPW='miofpwork'
      NPCKFFPW=1
      NEXPBFPW=6

      LIOFPD=.FALSE.
      CIOFPD='miofpdyn'
      NPCKFFPD=1
      NEXPBFPD=6

      LIOFPP=.FALSE.
      CIOFPP='miofpphy'
      NPCKFFPP=1
      NEXPBFPP=6

      LIOFPA=.FALSE.
      CIOFPA='miofpapa'
      NPCKFFPA=1
      NEXPBFPA=6

      LIOFP2=.FALSE.
      CIOFP2='miofp2'
      NPCKFFP2=1
      NEXPBFP2=6

      LIOFPEZO=.FALSE.
      CIOFPE='miofpezo'
      NPCKFFPE=1
      NEXPBFPE=6

      LIOFPEP=.FALSE.
      CIOFPEP='miofpezop'

      LIOFPED=.FALSE.
      CIOFPED='miofpezod'

!*       1.2   READ NAMELIST.

      CALL POSNAM(NULNAM,'NAMFPIOS')
      READ(NULNAM,NAMFPIOS)

      NFPXFLD=MIN(NFPXFLD,MAX(NFPDYNB,NFPPHYB))


!*       2.    PARAMETERS OUT OF USER CONTROL
!              ------------------------------


!*       2.1   Climatology & geometry buffer/workfile

      ALLOCATE(NSTARFPB(NFPTBSRL))
      WRITE(NULOUT,9990) 'NSTARFPB  ',SIZE(NSTARFPB  ),SHAPE(NSTARFPB  )
      CALL SUFPSC2B(LIOFPR,NRFPOS,NBLIOFPR,NIOBFFPR,CIOFPR,NIOFPR,
     & NSTARFPB,NLENRFPBL,ILENR,NFPROMAL,NFPTBSRL)


!*       2.2   Weights & adresses buffer/workfile

      ALLOCATE(NSTAWFPB(NFPTBSRL))
      WRITE(NULOUT,9990) 'NSTAWFPB  ',SIZE(NSTAWFPB  ),SHAPE(NSTAWFPB  )
      CALL SUFPSC2B(LIOFPW,NWFPOS,NBLIOFPW,NIOBFFPW,CIOFPW,NIOFPW,
     & NSTAWFPB,NLENWFPBL,ILENW,NFPROMAL,NFPTBSRL)


!*       2.3   Intermediate buffer/workfile to store fields after apache

      ALLOCATE(NSTAAFPB(NFPTBSRL))
      WRITE(NULOUT,9990) 'NSTAAFPB  ',SIZE(NSTAAFPB  ),SHAPE(NSTAAFPB  )
      CALL SUFPSC2B(LIOFPA,NAFPOS,NBLIOFPA,NIOBFFPA,CIOFPA,NIOFPA,
     & NSTAAFPB,NLENAFPBL,ILENA,NFPROMAL,NFPTBSRL)


!*       2.4   Dynamical fields buffer/workfile

      ALLOCATE(NSTADFPB(NFPTBSRL))
      WRITE(NULOUT,9990) 'NSTADFPB  ',SIZE(NSTADFPB  ),SHAPE(NSTADFPB  )
      CALL SUFPSC2B(LIOFPD,NFPDYNB,NBLIOFPD,NIOBFFPD,CIOFPD,NIOFPD,
     & NSTADFPB,NLENDFPBL,ILEND,NFPROMAL,NFPTBSRL)


!*       2.5   Physical fields buffer/workfile

      ALLOCATE(NSTAPFPB(NFPTBSRL))
      WRITE(NULOUT,9990) 'NSTAPFPB  ',SIZE(NSTAPFPB  ),SHAPE(NSTAPFPB  )
      CALL SUFPSC2B(LIOFPP,NFPPHYB,NBLIOFPP,NIOBFFPP,CIOFPP,NIOFPP,
     & NSTAPFPB,NLENPFPBL,ILENP,NFPROMAL,NFPTBSRL)

!*       2.5   Auxilary buffer #2

      ALLOCATE(NSTAFPAUX(NFPTBSRL))
      WRITE(NULOUT,9990) 'NSTAFPAUX ',SIZE(NSTAFPAUX ),SHAPE(NSTAFPAUX )
      CALL SUFPSC2B(LIOFP2,NFPVT0,NBLIOFP2,NIOBFFP2,CIOFP2,NIOFP2,
     & NSTAFPAUX,NLENAUXFPBL,ILEN2,NFPROMAL,NFPTBSRL)

!*       2.6   Extension zone for aladin

      IF (LFPEZO) THEN

!*      2.6.1   Climatology and geometry

        ALLOCATE(NSTAEFPB(NFPEBLKS))
        WRITE(NULOUT,9990) 'NSTAEFPB ',SIZE(NSTAEFPB ),SHAPE(NSTAEFPB )
        CALL SUFPSC2B(LIOFPEZO,NRFPOS,NBLIOFPE,NIOBFFPE,CIOFPE,NIOFPE,
     &   NSTAEFPB,NLENEFPBL,ILENE,NFPROMEL,NFPEBLKS)

!*      2.6.2   Dynamical fields

        ALLOCATE(NSTAEDFPB(NFPEBLKS))
        WRITE(NULOUT,9990) 'NSTAEDFPB',SIZE(NSTAEDFPB),SHAPE(NSTAEDFPB)
        CALL SUFPSC2B(LIOFPED,NFPDYNB,NBLIOEDFP,NIOBFFPED,CIOFPED,
     &   NIOFPED,NSTAEDFPB,NLENEDFPBL,ILENED,NFPROMEL,NFPEBLKS)

!*      2.6.3   Physical fields

        ALLOCATE(NSTAEPFPB(NFPEBLKS))
        WRITE(NULOUT,9990) 'NSTAEPFPB',SIZE(NSTAEPFPB),SHAPE(NSTAEPFPB)
        CALL SUFPSC2B(LIOFPEP,NFPPHYB,NBLIOEPFP,NIOBFFPEP,CIOFPEP,
     &   NIOFPEP,NSTAEPFPB,NLENEPFPBL,ILENEP,NFPROMEL,NFPEBLKS)

      ENDIF
!*


!*       3.    EVALUATE THE MEMORY LOST BY UNBALANCED PACKETS
!              ----------------------------------------------

      IF (NFPTBSRL.EQ.0) THEN
        ZLOST=0.
      ELSE
        ZLOST=REAL(NFPROMAL*NFPTBSRL-NFPRGPL)/REAL(NFPROMAL*NFPTBSRL)
      ENDIF
      IMEMLOST=NINT(REAL(MAX(ILEND,ILENP)+ILENR+ILENW)*ZLOST)


! -------------------------------------------------------------------

!*       4.  PRINT OUT FINAL VALUES
!            ----------------------

      WRITE(UNIT=NULOUT,FMT='(A)') ' '
      WRITE(NULOUT,'('' SUFPIOS PRINTS OUT'')')
      WRITE(NULOUT,'('' NLENRFPBL = '',I8,'' NLENWFPBL = '',I8,
     &               '' NLENDFPBL = '',I8,'' NLENPFPBL = '',I8,
     &               '' NLENAUXFPBL = '',I8)')
     &   NLENRFPBL,NLENWFPBL,NLENDFPBL,NLENPFPBL,NLENAUXFPBL
      WRITE(UNIT=NULOUT,FMT='(A)') ' '
      WRITE(NULOUT,'('' TOTAL MEMORY LOST IN WORDS = '',I8)')IMEMLOST
      WRITE(UNIT=NULOUT,FMT='(A)') ' '
      WRITE(NULOUT,*) 
     & ' (IFPCT NSTARFPB NSTAWFPB NSTADFPB NSTAPFPB NSTAAFPB NSTAFPAUX)'
      DO JSLBR=1,NFPTBSRL
        WRITE(NULOUT,'(I6,5I9)') JSLBR,NSTARFPB(JSLBR),NSTAWFPB(JSLBR),
     &   NSTADFPB(JSLBR),NSTAPFPB(JSLBR),NSTAAFPB(JSLBR),
     &   NSTAFPAUX(JSLBR)
      ENDDO
      WRITE(UNIT=NULOUT,FMT='(A)') ' '
      WRITE(NULOUT,'('' LIOFPR = '',L2,'' LIOFPW = '',L2,'' LIOFPA = '',
     & L2,'' LIOFPD = '',L2,'' LIOFPP = '',L2,'' LIOFP2 = '',L2)') 
     & LIOFPR,LIOFPW,LIOFPA,LIOFPD,LIOFPP,LIOFP2
      IF (LIOFPR) THEN
        WRITE(NULOUT,'('' CIOFPR = '',A)') CIOFPR
        WRITE(NULOUT,'('' NPCKFFPR = '',I6,'' NEXPBFPR = '',I6,
     &   '' NBLIOFPR = '',I6,'' NIOBFFPR = '',I6)')
     &   NPCKFFPR,NEXPBFPR,NBLIOFPR,NIOBFFPR
      ENDIF
      IF (LIOFPW) THEN
        WRITE(NULOUT,'('' CIOFPW = '',A)') CIOFPW
        WRITE(NULOUT,'('' NPCKFFPW = '',I6,'' NEXPBFPW = '',I6,
     &   '' NBLIOFPW = '',I6,'' NIOBFFPW = '',I6)')
     &   NPCKFFPW,NEXPBFPW,NBLIOFPW,NIOBFFPW
      ENDIF
      IF (LIOFPD) THEN
        WRITE(NULOUT,'('' CIOFPD = '',A)') CIOFPD
        WRITE(NULOUT,'('' NPCKFFPD = '',I6,'' NEXPBFPD = '',I6,
     &   '' NBLIOFPD = '',I6,'' NIOBFFPD = '',I6)')
     &   NPCKFFPD,NEXPBFPD,NBLIOFPD,NIOBFFPD
      ENDIF
      IF (LIOFPP) THEN
        WRITE(NULOUT,'('' CIOFPP = '',A)') CIOFPP
        WRITE(NULOUT,'('' NPCKFFPP = '',I6,'' NEXPBFPP = '',I6,
     &   '' NBLIOFPP = '',I6,'' NIOBFFPP = '',I6)')
     &   NPCKFFPP,NEXPBFPP,NBLIOFPP,NIOBFFPP
      ENDIF
      IF (LIOFPA) THEN
        WRITE(NULOUT,'('' CIOFPA = '',A)') CIOFPA
        WRITE(NULOUT,'('' NPCKFFPA = '',I6,'' NEXPBFPA = '',I6,
     &   '' NBLIOFPA = '',I6,'' NIOBFFPA = '',I6)')
     &   NPCKFFPA,NEXPBFPA,NBLIOFPA,NIOBFFPA
      ENDIF
      IF (LIOFP2) THEN
        WRITE(NULOUT,'('' CIOFP2 = '',A)') CIOFP2
        WRITE(NULOUT,'('' NPCKFFP2 = '',I6,'' NEXPBFP2 = '',I6,
     &   '' NBLIOFP2 = '',I6,'' NIOBFFP2 = '',I6)')
     &   NPCKFFP2,NEXPBFP2,NBLIOFP2,NIOBFFP2
      ENDIF
      IF (LFPEZO) THEN
        WRITE(UNIT=NULOUT,FMT='(A)') ' '
        WRITE(NULOUT,'('' NLENEFPBL = '',I6,
     &   '' NLENEDFPBL = '',I6,'' NLENEPFPBL = '',I6)') 
     &   NLENEFPBL,NLENEDFPBL,NLENEPFPBL
        WRITE(NULOUT,*) ' (IECT NSTAEFPB NSTAEDFPB NSTAEPFPB)'
        DO JECT=1,NFPEBLKS
          WRITE(NULOUT,'(I6,3I9)') JECT, 
     &     NSTAEFPB(JECT),NSTAEDFPB(JECT),NSTAEPFPB(JECT)
        ENDDO
        WRITE(NULOUT,'('' LIOFPEZO = '',L2,'' LIOFPED = '',L2,
     &   '' LIOFPEP = '',L2L2)') LIOFPEZO, LIOFPED, LIOFPEP
        IF (LIOFPEZO) THEN
          WRITE(NULOUT,'('' CIOFPE = '',A)') CIOFPE
          WRITE(NULOUT,'('' NPCKFFPE = '',I6,'' NEXPBFPE = '',I6,
     &     '' NBLIOFPE = '',I6,'' NIOBFFPE = '',I6)')
     &     NPCKFFPE,NEXPBFPE,NBLIOFPE,NIOBFFPE
        ENDIF
        IF (LIOFPED) THEN
          WRITE(NULOUT,'('' CIOFPED = '',A)') CIOFPED
          WRITE(NULOUT,'('' NBLIOEDFP = '',I6,'' NIOBFFPED = '',I6)')
     &     NBLIOEDFP,NIOBFFPED
        ENDIF
        IF (LIOFPEP) THEN
          WRITE(NULOUT,'('' CIOFPEP = '',A)') CIOFPEP
          WRITE(NULOUT,'('' NBLIOEPFP = '',I6,'' NIOBFFPEP = '',I6)')
     &     NBLIOEPFP,NIOBFFPEP 
        ENDIF
      ENDIF
      WRITE(UNIT=NULOUT,FMT='(A)') ' '
      WRITE(NULOUT,'('' NFPXFLD = '',I6)') NFPXFLD

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUFPIOS
