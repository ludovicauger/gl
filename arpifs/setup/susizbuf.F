      SUBROUTINE susizbuf(KSLWIDE, KSLWID2, KSIZE)
!****-------------------------------------------------------------------
!**** DECK susizbuf : compute size of buffer
!**** -------------
!**** Authors       : V.Casse 11/94
!****-------------------------------------------------------------------
!****           IBL IAL    IZ     IB IA
!****    |---------|----------------|----------|||
!****              y    KSLWID2-1   x    IQ    IR
!****    IBL, IAL, IB and IA are smaller than NLSWIDE
!****    IBL+1+IAL can not be released before the lagged computation of y
!****    IB +1+IA  can not be released before the lagged computation of x
!****    IZ = KSLWID2 + 1 - (1+IAL+IB+1) may be negative !
!****        number of packets which can be released
!****    IQ = MAX(0, IAL + IZ) = MAX(0, KSLWID2 - IB - 1)
!****        number of packets in ]y,x[ available for lagged computation
!****    IR = NTASK - 1 packets for the others tasks
!****    IS = IQ + IR
!****-------------------------------------------------------------------
!*(I) KSLWIDE     : number of latitude needed before and after a given latitude
!*                  to made the lagged part of computations
!*(O) KSLWID2     : lag between normal computation and lagged part in SCAN2M*
!*                  (usually : KSLWID2 =< KSLWIDE)
!*(O) KSIZE       : size of buffer
!*
!* YOMCT0 :
!*          NTASKS : number of tasks
!* YOMDIM :
!*          NDGL   : number of latitudes
!*          NDGSA  : first packet
!* YOMSC2 :
!*          NSLBR  : last packet
!*          NSLBCT(1,x) : first latitude of packet x
!*          NSLBCT(2,x) : last latitude of packet x
!
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of code under LRPOLE.
!**---------------------------------------------------------------------

      USE YOMCT0   , ONLY : NTASKS
      USE YOMDIM   , ONLY : NDGL     ,NDGSUR   ,NDGSA
      USE YOMSC2   , ONLY : NSLBCT   ,NSLBR

      IMPLICIT LOGICAL(L)


      INTEGER KSLWIDE, KSLWID2, KSIZE
!**---------------------------------------------------------------------
!*    IPB(x)      : number of packets to have KSLWIDE latitudes before packet x
!*    IPA(x)      : number of packets to have KSLWIDE latitudes after packet x
!**---------------------------------------------------------------------
      INTEGER     IPB(NDGSA:NSLBR), IPA(NDGSA:NSLBR)
!**---------------------------------------------------------------------

      KSLWID2 = KSLWIDE

      DO JJPCT = NDGSA, NSLBR
        JJS = 0
        IB = 0
        DO JJ = 1, MIN(KSLWID2, JJPCT-NDGSA)
          JJS = JJ
          IB = IB + NSLBCT(2,JJPCT-JJ) - NSLBCT(1,JJPCT-JJ) + 1
          IF ( IB .GE. KSLWIDE ) GOTO 1100
        ENDDO
 1100   IPB(JJPCT) = JJS

        JJS = 0
        IA = 0
        DO JJ = 1, MIN(KSLWID2, NSLBR-JJPCT)
          JJS = JJ
          IA = IA + NSLBCT(2,JJPCT+JJ) - NSLBCT(1,JJPCT+JJ) + 1
          IF ( IA .GE. KSLWIDE ) GOTO 1200
        ENDDO
 1200   IPA(JJPCT) = JJS
      ENDDO

!ccc in scan2m we use KSLWIDE even if KSLWID2 < KSLWIDE
!ccc  KSLWID2 = IPA(NDGSA-1+ISMAX(IPA,NSLBR-NDGSA+1,1))
!**---------------------------------------------------------------------

      KSIZE = 0

      DO JJPCT = NDGSA + KSLWID2, NSLBR
        IBL = IPB(JJPCT - KSLWID2)
        IAL = IPA(JJPCT - KSLWID2)
        IB  = IPB(JJPCT)
        IA  = IPA(JJPCT)

        IF ( NTASKS - 1 .GT. 0 ) THEN
          II = MIN(KSLWID2 + 1, 1 + IAL + IB + 1)
          IS = MAX(0, KSLWID2 - 1 - IB) + NTASKS - 1
        ELSE
          II = KSLWID2 + 1
          IS = 0
        ENDIF

! it is not possible to go further than the end !

        IS = MIN(IS, NSLBR - JJPCT)

! at the beginning and near the end, NDGSUR packets may be allocated
!       in the same time.

        IMIN = MAX(NDGSA, JJPCT - KSLWID2 - IBL)
        IMAX = JJPCT + IS

        DO JL = NSLBCT(1,IMIN), NSLBCT(2,IMAX)
          IF ( JL .GE. 1 .AND. JL .LE. (NDGSUR-1) ) IS = IS + 1
          IF ( JL .EQ. NDGSUR ) IS = IS + 1
          IF ( JL .EQ. (NDGL+1-NDGSUR) ) IS = IS + 1
          IF ( JL .LE. NDGL .AND. JL .GE. (NDGL+2-NDGSUR) ) IS = IS + 1
        ENDDO

        KSIZE = MAX(KSIZE, IBL + II + IS)
      ENDDO
!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE susizbuf
