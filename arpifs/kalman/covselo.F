      SUBROUTINE COVSELO

!**** *COVSELO*  - Mark useless obs for the analysis

!     Purpose.
!     --------
!           Assimilation with the Kalman Filter

!**   Interface.
!     ----------
!        *CALL* *COVSELO

!     Explicit arguments :
!     --------------------
!         None.

!     Implicit arguments :
!     --------------------
!        input  : YOMOBA
!        output : id. with inactive trains and wagons marked

!     Method.
!     -------
!       Mark and count useful obs in ROBSAR
!         Criteria for trains:
!        * The train quality code NCMOFL must be zero (good station)
!        * There must be at least one useful wagon
!         Criteria for wagons:
!        * The quality code NCMFLG must be 4 or 104 (good obs)
!        * The level NCMPOB must be 500hPa
!        * The variable type NCMVNM must 1,2,3 or 4
!                                       (u,v,z or T)
!     The marker of uselessness is 999 in NCMOFL or NCMFLG, exclusive

!     Externals.
!     ----------
!       none. called by COVSMOB called by COVANA called by COV2

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-11-24 Francois Bouttier
!        Modified : 95-09-20 Heikki Jarvinen (New CMA- file format)
!     ------------------------------------------------------------------

      USE PARDIMO  , ONLY : JPNOTP
      USE YOMDIMO  , ONLY : NOBSLN
      USE YOMLUN   , ONLY : NULOUT
      USE YOMOBA   , ONLY : ROBSAR   ,MOBDD1   ,MOBPNT   ,MPROTP   ,
     &            MNBOTP
      USE YOMCMA   , ONLY : LECFIO
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMNLV   ,NCMSID
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMFLG   ,NCMVAR
      USE YOMCMDDR , ONLY : NCD1DR   ,NCD1MR   ,NCD1RM

      IMPLICIT LOGICAL(L)


      CHARACTER CLOMM*8
#include "fcobs.h"

!*    1. Select the useful obs
!        ---------------------


!      2.1 Selection criteria

      WRITE(NULOUT,*) ' ----------Start of COVSELO------------ '
      WRITE(NULOUT,*) ' Selection of the few useful observations'
      WRITE(NULOUT,*) ' '

      WRITE(NULOUT,*) ' Global length of obs array   :',NOBSLN
      IOBTOT2=0
      IMAXTR2=0
      IWGTOT1=0
      IWGTOT2=0
      ILENGT2=0
      IOBSL2=0

!        Loop on types

      IF (.NOT.LECFIO) GOTO 200
      DO JTYP=1,JPNOTP
        WRITE(NULOUT,*) '  Processing obs type no.',JTYP,' :'
        IOBTOT1=MOBDD1(NCD1DR,JTYP)
        IMAXTR1=MOBDD1(NCD1MR,JTYP)
        ILENGT1=MOBDD1(NCD1RM,JTYP)
        WRITE(NULOUT,*) '   Characteristics of the input obs :'
        WRITE(NULOUT,*) '          Number of trains      :',IOBTOT1
        WRITE(NULOUT,*) '          Max length of a train :',IMAXTR1
        WRITE(NULOUT,*) '          Length of the file    :',ILENGT1
        INTYP=0

!            Loop on trains

        DO JLOC=1,MNBOTP(JTYP)
          IALOC=MOBPNT(MPROTP(JTYP)+JLOC)
          WRITE(CLOMM,'(A8)') INTREA(ROBSAR(IALOC+NCMSID))
!cc      WRITE(NULOUT,*) '    Obs no.',JLOC,' add=',IALOC,':'
!cc      WRITE(NULOUT,*) '    input:',INTREA(ROBSAR(IALOC+NCMRLN)),' bytes in ',
!cc     1                INTREA(ROBSAR(IALOC+NCMNLV)),' wagons'
          IWGTOT1=IWGTOT1+INTREA(ROBSAR(IALOC+NCMNLV))
!       Select obs train if quality code=0
!cc      WRITE(NULOUT,*) '    Quality code=',INTREA(ROBSAR(IALOC+NCMOFL))
!-hj
!-hj  Flag handling remains to be sorted out
!-hj
!-hj  IF(INTREA(ROBSAR(IALOC+NCMOFL)).EQ.0) THEN
          iflg = 0
          if(iflg.eq.0) then
!-hj

!cc        WRITE(NULOUT,*) '    is selected'
            IOBTOT2=IOBTOT2+1
            ILEN2=0

!                Loop on wagons

            DO JWAG=1,INTREA(ROBSAR(IALOC+NCMNLV))
              ICMHLN = INTREA(ROBSAR(IALOC+NCMHLN))
              IBODLN = INTREA(ROBSAR(IALOC+NCMBLN))
              IAWAG=IALOC+ICMHLN+(JWAG-1)*IBODLN
!cc        WRITE(NULOUT,*) '           Wagon no.',JWAG
!-hj
!-hj  Flag handling remains to be sorted out
!-hj
!-hj  IFLG=INTREA(ROBSAR(IAWAG+NCMFLG))
              iflg = 0

!-hj
!-hj    ZPOB=ROBSAR(IAWAG+NCMPOB)
              ZPOB = 50000.
!-hj
              IVNM=INTREA(ROBSAR(IAWAG+NCMVNM))
              ZVAR=ROBSAR(IAWAG+NCMVAR)
!cc        WRITE(NULOUT,*) '           quality=',IFLG,
!cc     1   ' level=',ZPOB,' var=',IVNM,' val=',ZVAR
!         Select wagon if quality code=4 or 104
!         and level=850,700,500,200
!         and variable=(u,v,t,z)=1,2,3,4
              IF (((IFLG.EQ.4).OR.(IFLG.EQ.104)).AND.
     &         (ZPOB.EQ.50000.).AND.
     &         ((IVNM.EQ.1).OR.(IVNM.EQ.2).OR.(IVNM.EQ.3).OR.
     &         (IVNM.EQ.4))) THEN
!cc          WRITE(NULOUT,*) '         wagon selected****'
                ILEN2=ILEN2+IBODLN
                IWGTOT2=IWGTOT2+1
              ELSE
!cc          WRITE(NULOUT,*) '         wagon rejected'
!         Mark wagon as rejected
!-hj
!-hj  Flag handling remains to be sorted out
!-hj
                ROBSAR(IAWAG+NCMFLG)=REAINT(999)
              ENDIF
            ENDDO

!                   End of wagons loop

!        NCMLET-2= length of header in file (NCMLET in array)
            IF(ILEN2.GT.0) THEN
!            At least one wagon has been selected, include the train

              ICMHLN = INTREA(ROBSAR(IAWAG+NCMHLN))

              ILENGT2=ILENGT2+ILEN2+ICMHLN-2
              IOBSL2=IOBSL2+ILEN2+ICMHLN
!cc        WRITE(NULOUT,*) '        selected train length is ',
!cc     1   ILEN2+NCMLET
              IF(ILEN2+ICMHLN-2.GT.IMAXTR2) IMAXTR2=ILEN2+ICMHLN-2
              INTYP=INTYP+1
            ELSE
!           No wagon has been selected, reject all the train
!cc          WRITE(NULOUT,*) '       no wagon accepted, train cancelled'
!-hj
!-hj      ROBSAR(IALOC+NCMOFL)=REAINT(999)
!-hj
              IOBTOT2=IOBTOT2-1
            ENDIF
          ELSE
!cc        WRITE(NULOUT,*) '     is not selected'
!       Mark train as rejected
!-hj
!-hj    ROBSAR(IALOC+NCMOFL)=REAINT(999)
!-hj
          ENDIF
        ENDDO

!            End of train loop

        WRITE(NULOUT,*) '     Selected in that type : ',INTYP
      ENDDO

!         End of the type loop

200   CONTINUE
      WRITE(NULOUT,*) '     End of the selection.'
      WRITE(NULOUT,*) '         Total trains selected :',IOBTOT2
      WRITE(NULOUT,*) '         Max length of a train :',IMAXTR2
      WRITE(NULOUT,*) '         Total wagons on input :',IWGTOT1
      WRITE(NULOUT,*) '         Total wagons selected :',IWGTOT2
      WRITE(NULOUT,*) '         Length of the file    :',ILENGT2
      WRITE(NULOUT,*) '         Length of the arrays  :',IOBSL2
      WRITE(NULOUT,*) ' -----------End of COVSELO------------ '

      RETURN
      END SUBROUTINE COVSELO
