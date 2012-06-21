      SUBROUTINE SUALOBS

!**** *SUALOBS* - Allocate the OBS. RELATED arrays

!     Purpose.
!     -------
!           Allocation of the tables needed for obs computations

!     Interface.
!     ---------
!           SUALOBS is called from routine SUALLO

!     Author: DRASKO VASILJEVIC
!     Date  : 90-03-28

!     Modifications.
!     -------------
!             JEAN PAILLEUX  90-05-10
!             D. VASILEVIC   90-11-12
!             PATRICK MOLL   28/01/91
!             JEAN PAILLEUX  91-07-26: add pointers for Ts,Ws and
!                            snow at the observation point
!             JEAN PAILLEUX  91-09-08: add arrays for scatterometer
! P.Courtier and M.Hamrud 91-09-26 : cleaning (again!)
!             ERIK ANDERSSON 92-03-04: add lowest level u & v for TOVS
!             Ph. Caille     27-01-92: add arrays for excluded data in
!                                      the french O.I.
!             ERIK ANDERSSON 92-07-15: SATEM DZ and PWC.
!             Ph. Caille     02-04-93: CMAFOC developments
!             J.N Thepaut    29-06-93: #?!@@&%*?!? (and I am polite)
!             Mike Fisher    04-01-95: Allocate GOMMV5, etc.
!             D. Giard       06-06-95: yomdimv moved to pardimo, yomdimo
!             B. Urban       20-02-97: allocation of ECCLI*
!                                      for surface climatology
!             F. Taillefer   02-06-97: allocation of DL and DM
!             ERIK ANDERSSON 97-11-14: GOM-variables more flexible
!             F. Taillefer   97-10-09: allocation of model errors at the obs.
!                                      point (moved from SUALGES)
!             F. Veerse      97-12-01: remove the not yet defined LOBCLN !
!    -------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NCONF    ,LCANARI  ,LSIMOB   ,LALLOPR
      USE YOMCMA   , ONLY : NMXOTP
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NFLEVG
      USE YOMDIMO  , ONLY : NOBTOT   ,NOBSLN   ,NLATM    ,NMXSOBT  ,
     &            NMXAREA  ,NMXOBS   ,NMXSET   ,NMXLEN   ,NOBTOV   ,
     &            NOBSCA   ,NOBNTV   ,NOBFNUM  ,NLSAT    ,NMXTCHU  ,
     &            NDZLAY
      USE YOMOBA   , ONLY : ROBSAR   ,ROBDD1   ,ROBDD2   ,MOBDD1   ,
     &            MOBDD2   ,COBDD1   ,COBDD2   ,MCMRLS   ,MOBPNT   ,
     &            MAPOMM
      USE YOMECTAB , ONLY : MPROMOBS
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMOBCLN , ONLY : RPREG
      USE YOMTVRAD , ONLY : RADPRE   ,MNRCH    ,MCHNUM   ,VCOINV   ,
     &            MNDZL    ,MDZLNH   ,MDZLNL   ,VDZCOR   ,OERRDZ   ,
     &            MNPWCL   ,MPWCLNH  ,MPWCLNL  ,TMINRT   ,TMAXRT   ,
     &            QMINRT   ,O3CLRT   ,JPSRET
      USE YOMMVO   , ONLY :
     &            GOMU     ,GOMV     ,GOMT     ,GOMQ     ,
     &            GOMO3    ,GOMCLW   ,GOMCIW   ,GOMCC    ,
     &            GOMU5    ,GOMV5    ,GOMT5    ,GOMQ5    ,
     &            GOMO35   ,GOMCLW5  ,GOMCIW5  ,GOMCC5   ,
     &            GOSP     ,GOSTS    ,
     &            GOSWS    ,GOSSN    ,GOSZ0    ,GOSWL    ,GOSP5    ,
     &            GOSTS5   ,GOSWS5   ,GOSSN5   ,GOSZ05   ,GOSWL5   ,
     &            GSMU     ,GSMV     ,GSMT     ,GSMQ     ,
     &            GSMO3    ,GSMCLW   ,GSMCIW   ,GSMCC    ,
     &            GSMU5    ,GSMV5    ,GSMT5    ,GSMQ5    ,
     &            GSMO35   ,GSMCLW5  ,GSMCIW5  ,GSMCC5   ,
     &            GSSP     ,GSSTS    ,
     &            GSSWS    ,GSSSN    ,GSSZ0    ,GSSWL    ,GSSUL    ,
     &            GSSVL    ,GSSP5    ,GSSTS5   ,GSSWS5   ,GSSSN5   ,
     &            GSSZ05   ,GSSWL5   ,GSSUL5   ,GSSVL5   ,GSCU     ,
     &            GSCV     ,GSCT     ,GSCQ     ,GSCPS    ,GSCTS    ,
     &            GSCZ0    ,GSCU5    ,GSCV5    ,GSCT5    ,GSCQ5    ,
     &            GSCPS5   ,GSCTS5   ,GSCZ05   ,
     &            LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ    ,
     &            LGOMO3   ,LGOMCLW  ,LGOMCIW  ,LGOMCC   ,
     &            LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ    ,
     &            LGSMO3   ,LGSMCLW  ,LGSMCIW  ,LGSMCC
      USE YOMCTOBS , ONLY : ECALBE   ,ECCORI   ,ECEMIS   ,ECLSMA   ,
     &            ECOROG   ,ECVEGE   ,ECPRWA   ,ECPRSN   ,ECARG    ,
     &            ECSAB    ,ECHV     ,ECZ0H    ,ECDL     ,ECDM     ,
     &            ECCLITS  ,ECCLITP  ,ECCLIWS  ,ECCLIWP  ,ECCLISN
      USE QAOBEX   , ONLY : MOXPNT   ,MOPOSI
      USE QARBUR   , ONLY : EMMZ     ,EMMH     ,EMMST
      USE YOMPHY   , ONLY : LSOLV
      USE YOMVRTL  , ONLY : LOBSTL
      USE YOMCMDDR , ONLY : NLEND1I  ,NLEND1R  ,NLEND2I  ,NLEND2R

      IMPLICIT LOGICAL (L)


!    -------------------------------------------------------------------
!*          1.   OBS ARRAYS AND ITS RELATED TABLES
!                ---------------------------------

      LLP = LALLOPR
      IU = NULOUT
      IF (LLP) WRITE(NULOUT,'('' SUALOBS PRINTOUTS '')')
      IF(NOBSLN.GT.0.AND..NOT.ALLOCATED(ROBSAR)) THEN
        ALLOCATE(ROBSAR (NOBSLN))
        IF(LLP)WRITE(IU,9) 'ROBSAR   ',SIZE(ROBSAR   ),SHAPE(ROBSAR   )
      ENDIF
      IF(MAX(NMXOTP,NOBFNUM).GT.0.AND..NOT.ALLOCATED(MOBDD1)) THEN
        ALLOCATE(MOBDD1(NLEND1I,MAX(NMXOTP,NOBFNUM)))
        IF(LLP)WRITE(IU,9) 'MOBDD1   ',SIZE(MOBDD1   ),SHAPE(MOBDD1   )
        ALLOCATE(MOBDD2(NLEND2I,MAX(NMXOTP,NOBFNUM)))
        IF(LLP)WRITE(IU,9) 'MOBDD2   ',SIZE(MOBDD2   ),SHAPE(MOBDD2   )
        ALLOCATE(ROBDD1(NLEND1R,MAX(NMXOTP,NOBFNUM)))
        IF(LLP)WRITE(IU,9) 'ROBDD1   ',SIZE(ROBDD1   ),SHAPE(ROBDD1   )
        ALLOCATE(ROBDD2(NLEND2R,MAX(NMXOTP,NOBFNUM)))
        IF(LLP)WRITE(IU,9) 'ROBDD2   ',SIZE(ROBDD2   ),SHAPE(ROBDD2   )
        ALLOCATE(COBDD1(MAX(NMXOTP,NOBFNUM)))
        IF(LLP)WRITE(IU,9) 'COBDD1   ',SIZE(COBDD1   ),SHAPE(COBDD1   )
        ALLOCATE(COBDD2(MAX(NMXOTP,NOBFNUM)))
        IF(LLP)WRITE(IU,9) 'COBDD2   ',SIZE(COBDD2   ),SHAPE(COBDD2   )
      ENDIF  
      ALLOCATE(MCMRLS(MAX(NLATM,NDGL)+1))
      IF(LLP)WRITE(IU,9) 'MCMRLS   ',SIZE(MCMRLS   ),SHAPE(MCMRLS   )
      IF(NOBTOT.GT.0) THEN
        ALLOCATE(MOBPNT(NOBTOT))
        IF(LLP)WRITE(IU,9) 'MOBPNT   ',SIZE(MOBPNT   ),SHAPE(MOBPNT   )
        ALLOCATE(MAPOMM(NOBTOT))
        IF(LLP)WRITE(IU,9) 'MAPOMM   ',SIZE(MAPOMM   ),SHAPE(MAPOMM   )
      ENDIF  
      IF(.NOT.LSIMOB) THEN
        ALLOCATE(MPROMOBS(NDGSA:NDGEN))
        IF(LLP)WRITE(IU,9) 'MPROMOBS ',SIZE(MPROMOBS ),SHAPE(MPROMOBS )
      ENDIF  

      IF ( LCANARI .AND. NMXOBS.GT.0 ) THEN
        ALLOCATE(MOXPNT(NMXOBS))
        IF(LLP)WRITE(IU,9) 'MOXPNT   ',SIZE(MOXPNT   ),SHAPE(MOXPNT   )
        ALLOCATE(MOPOSI(NMXOBS))
        IF(LLP)WRITE(IU,9) 'MOPOSI   ',SIZE(MOPOSI   ),SHAPE(MOPOSI   )
      ENDIF

!    -------------------------------------------------------------------
!*          2.  ARRAYS OF MODEL VAR AT OBS POINTS (YOMMVO)
!               ------------------------------------------

!*          2.1. ALLOCATION OF THE BIG ARRAYS

      IF(.NOT.(LSIMOB.AND.NCONF.NE.322)) THEN

        IF(LGOMU) THEN
          ALLOCATE(GOMU  (NFLEVG,NOBNTV))
          IF(LLP)WRITE(IU,9) 'GOMU     ',SIZE(GOMU  ),SHAPE(GOMU  )
        ENDIF
        IF(LGOMV) THEN
          ALLOCATE(GOMV  (NFLEVG,NOBNTV))
          IF(LLP)WRITE(IU,9) 'GOMV     ',SIZE(GOMV  ),SHAPE(GOMV  )
        ENDIF
        IF(LGOMT) THEN
          ALLOCATE(GOMT  (NFLEVG,NOBNTV))
          IF(LLP)WRITE(IU,9) 'GOMT     ',SIZE(GOMT  ),SHAPE(GOMT  )
        ENDIF
        IF(LGOMQ) THEN
          ALLOCATE(GOMQ  (NFLEVG,NOBNTV))
          IF(LLP)WRITE(IU,9) 'GOMQ     ',SIZE(GOMQ  ),SHAPE(GOMQ  )
        ENDIF
        IF(LGOMO3) THEN
          ALLOCATE(GOMO3 (NFLEVG,NOBNTV))
          IF(LLP)WRITE(IU,9) 'GOMO3    ',SIZE(GOMO3 ),SHAPE(GOMO3 )
        ENDIF
        IF(LGOMCLW) THEN
          ALLOCATE(GOMCLW(NFLEVG,NOBNTV))
          IF(LLP)WRITE(IU,9) 'GOMCLW   ',SIZE(GOMCLW),SHAPE(GOMCLW)
        ENDIF
        IF(LGOMCIW) THEN
          ALLOCATE(GOMCIW(NFLEVG,NOBNTV))
          IF(LLP)WRITE(IU,9) 'GOMCIW   ',SIZE(GOMCIW),SHAPE(GOMCIW)
        ENDIF
        IF(LGOMCC) THEN
          ALLOCATE(GOMCC (NFLEVG,NOBNTV))
          IF(LLP)WRITE(IU,9) 'GOMCC    ',SIZE(GOMCC ),SHAPE(GOMCC )
        ENDIF

        ALLOCATE(GOSP  (NOBNTV))
        IF(LLP)WRITE(IU,9) 'GOSP     ',SIZE(GOSP     ),SHAPE(GOSP     )
        ALLOCATE(GOSTS (NOBNTV))
        IF(LLP)WRITE(IU,9) 'GOSTS    ',SIZE(GOSTS    ),SHAPE(GOSTS    )
        ALLOCATE(GOSWS (NOBNTV))
        IF(LLP)WRITE(IU,9) 'GOSWS    ',SIZE(GOSWS    ),SHAPE(GOSWS    )
        ALLOCATE(GOSSN (NOBNTV))
        IF(LLP)WRITE(IU,9) 'GOSSN    ',SIZE(GOSSN    ),SHAPE(GOSSN    )
        ALLOCATE(GOSZ0 (NOBNTV))
        IF(LLP)WRITE(IU,9) 'GOSZ0    ',SIZE(GOSZ0    ),SHAPE(GOSZ0    )
        ALLOCATE(GOSWL (NOBNTV))
        IF(LLP)WRITE(IU,9) 'GOSWL    ',SIZE(GOSWL    ),SHAPE(GOSWL    )

        IF(LGSMU) THEN
          ALLOCATE(GSMU  (NFLEVG,NOBTOV))
          IF(LLP)WRITE(IU,9) 'GSMU     ',SIZE(GSMU  ),SHAPE(GSMU  )
        ENDIF
        IF(LGSMV) THEN
          ALLOCATE(GSMV  (NFLEVG,NOBTOV))
          IF(LLP)WRITE(IU,9) 'GSMV     ',SIZE(GSMV  ),SHAPE(GSMV  )
        ENDIF
        IF(LGSMT) THEN
          ALLOCATE(GSMT  (NFLEVG,NOBTOV))
          IF(LLP)WRITE(IU,9) 'GSMT     ',SIZE(GSMT  ),SHAPE(GSMT  )
        ENDIF
        IF(LGSMQ) THEN
          ALLOCATE(GSMQ  (NFLEVG,NOBTOV))
          IF(LLP)WRITE(IU,9) 'GSMQ     ',SIZE(GSMQ  ),SHAPE(GSMQ  )
        ENDIF
        IF(LGSMO3) THEN
          ALLOCATE(GSMO3 (NFLEVG,NOBTOV))
          IF(LLP)WRITE(IU,9) 'GSMO3    ',SIZE(GSMO3 ),SHAPE(GSMO3 )
        ENDIF
        IF(LGSMCLW) THEN
          ALLOCATE(GSMCLW(NFLEVG,NOBTOV))
          IF(LLP)WRITE(IU,9) 'GSMCLW   ',SIZE(GSMCLW),SHAPE(GSMCLW)
        ENDIF
        IF(LGSMCIW) THEN
          ALLOCATE(GSMCIW(NFLEVG,NOBTOV))
          IF(LLP)WRITE(IU,9) 'GSMCIW   ',SIZE(GSMCIW),SHAPE(GSMCIW)
        ENDIF
        IF(LGSMCC) THEN
          ALLOCATE(GSMCC (NFLEVG,NOBTOV))
          IF(LLP)WRITE(IU,9) 'GSMCC    ',SIZE(GSMCC ),SHAPE(GSMCC )
        ENDIF

        ALLOCATE(GSSP  (NOBTOV))
        IF(LLP)WRITE(IU,9) 'GSSP     ',SIZE(GSSP     ),SHAPE(GSSP     )
        ALLOCATE(GSSTS (NOBTOV))
        IF(LLP)WRITE(IU,9) 'GSSTS    ',SIZE(GSSTS    ),SHAPE(GSSTS    )
        ALLOCATE(GSSWS (NOBTOV))
        IF(LLP)WRITE(IU,9) 'GSSWS    ',SIZE(GSSWS    ),SHAPE(GSSWS    )
        ALLOCATE(GSSSN (NOBTOV))
        IF(LLP)WRITE(IU,9) 'GSSSN    ',SIZE(GSSSN    ),SHAPE(GSSSN    )
        ALLOCATE(GSSZ0 (NOBTOV))
        IF(LLP)WRITE(IU,9) 'GSSZ0    ',SIZE(GSSZ0    ),SHAPE(GSSZ0    )
        ALLOCATE(GSSWL (NOBTOV))
        IF(LLP)WRITE(IU,9) 'GSSWL    ',SIZE(GSSWL    ),SHAPE(GSSWL    )
        IF(.NOT.LGSMU) THEN
          ALLOCATE(GSSUL (NOBTOV))
          IF(LLP)WRITE(IU,9) 'GSSUL    ',SIZE(GSSUL ),SHAPE(GSSUL )
        ENDIF
        IF(.NOT.LGSMV) THEN
          ALLOCATE(GSSVL (NOBTOV))
          IF(LLP)WRITE(IU,9) 'GSSVL    ',SIZE(GSSVL ),SHAPE(GSSVL )
        ENDIF

        ALLOCATE(GSCU  (NOBSCA))
        IF(LLP)WRITE(IU,9) 'GSCU     ',SIZE(GSCU     ),SHAPE(GSCU     )
        ALLOCATE(GSCV  (NOBSCA))
        IF(LLP)WRITE(IU,9) 'GSCV     ',SIZE(GSCV     ),SHAPE(GSCV     )
        ALLOCATE(GSCT  (NOBSCA))
        IF(LLP)WRITE(IU,9) 'GSCT     ',SIZE(GSCT     ),SHAPE(GSCT     )
        ALLOCATE(GSCQ  (NOBSCA))
        IF(LLP)WRITE(IU,9) 'GSCQ     ',SIZE(GSCQ     ),SHAPE(GSCQ     )
        ALLOCATE(GSCPS (NOBSCA))
        IF(LLP)WRITE(IU,9) 'GSCPS    ',SIZE(GSCPS    ),SHAPE(GSCPS    )
        ALLOCATE(GSCTS (NOBSCA))
        IF(LLP)WRITE(IU,9) 'GSCTS    ',SIZE(GSCTS    ),SHAPE(GSCTS    )
        ALLOCATE(GSCZ0 (NOBSCA))
        IF(LLP)WRITE(IU,9) 'GSCZ0    ',SIZE(GSCZ0    ),SHAPE(GSCZ0    )
      ENDIF

      IF (LOBSTL) THEN
        IF(LGOMU) THEN
          ALLOCATE(GOMU5 (NFLEVG,NOBNTV))
          IF(LLP)WRITE(IU,9) 'GOMU5    ',SIZE(GOMU5 ),SHAPE(GOMU5 )
        ENDIF
        IF(LGOMV) THEN
          ALLOCATE(GOMV5 (NFLEVG,NOBNTV))
          IF(LLP)WRITE(IU,9) 'GOMV5    ',SIZE(GOMV5 ),SHAPE(GOMV5 )
        ENDIF
        IF(LGOMT) THEN
          ALLOCATE(GOMT5 (NFLEVG,NOBNTV))
          IF(LLP)WRITE(IU,9) 'GOMT5    ',SIZE(GOMT5 ),SHAPE(GOMT5 )
        ENDIF
        IF(LGOMQ) THEN
          ALLOCATE(GOMQ5 (NFLEVG,NOBNTV))
          IF(LLP)WRITE(IU,9) 'GOMQ5    ',SIZE(GOMQ5 ),SHAPE(GOMQ5 )
        ENDIF
        IF(LGOMO3) THEN
          ALLOCATE(GOMO35(NFLEVG,NOBNTV))
          IF(LLP)WRITE(IU,9) 'GOMO35   ',SIZE(GOMO35),SHAPE(GOMO35)
        ENDIF
        IF(LGOMCLW) THEN
          ALLOCATE(GOMCLW5(NFLEVG,NOBNTV))
          IF(LLP)WRITE(IU,9) 'GOMCLW5  ',SIZE(GOMCLW5),SHAPE(GOMCLW5)
        ENDIF
        IF(LGOMCIW) THEN
          ALLOCATE(GOMCIW5(NFLEVG,NOBNTV))
          IF(LLP)WRITE(IU,9) 'GOMCIW5  ',SIZE(GOMCIW5),SHAPE(GOMCIW5)
        ENDIF
        IF(LGOMCC) THEN
          ALLOCATE(GOMCC5(NFLEVG,NOBNTV))
          IF(LLP)WRITE(IU,9) 'GOMCC5   ',SIZE(GOMCC5),SHAPE(GOMCC5)
        ENDIF

        ALLOCATE(GOSP5  (NOBNTV))
        IF(LLP)WRITE(IU,9) 'GOSP5    ',SIZE(GOSP5    ),SHAPE(GOSP5    )
        ALLOCATE(GOSTS5 (NOBNTV))
        IF(LLP)WRITE(IU,9) 'GOSTS5   ',SIZE(GOSTS5   ),SHAPE(GOSTS5   )
        ALLOCATE(GOSWS5 (NOBNTV))
        IF(LLP)WRITE(IU,9) 'GOSWS5   ',SIZE(GOSWS5   ),SHAPE(GOSWS5   )
        ALLOCATE(GOSSN5 (NOBNTV))
        IF(LLP)WRITE(IU,9) 'GOSSN5   ',SIZE(GOSSN5   ),SHAPE(GOSSN5   )
        ALLOCATE(GOSZ05 (NOBNTV))
        IF(LLP)WRITE(IU,9) 'GOSZ05   ',SIZE(GOSZ05   ),SHAPE(GOSZ05   )
        ALLOCATE(GOSWL5 (NOBNTV))
        IF(LLP)WRITE(IU,9) 'GOSWL5   ',SIZE(GOSWL5   ),SHAPE(GOSWL5   )

        IF(LGSMU) THEN
          ALLOCATE(GSMU5 (NFLEVG,NOBTOV))
          IF(LLP)WRITE(IU,9) 'GSMU5    ',SIZE(GSMU5 ),SHAPE(GSMU5 )
        ENDIF
        IF(LGSMV) THEN
          ALLOCATE(GSMV5 (NFLEVG,NOBTOV))
          IF(LLP)WRITE(IU,9) 'GSMV5    ',SIZE(GSMV5 ),SHAPE(GSMV5 )
        ENDIF
        IF(LGSMT) THEN
          ALLOCATE(GSMT5 (NFLEVG,NOBTOV))
          IF(LLP)WRITE(IU,9) 'GSMT5    ',SIZE(GSMT5 ),SHAPE(GSMT5 )
        ENDIF
        IF(LGSMQ) THEN
          ALLOCATE(GSMQ5 (NFLEVG,NOBTOV))
          IF(LLP)WRITE(IU,9) 'GSMQ5    ',SIZE(GSMQ5 ),SHAPE(GSMQ5 )
        ENDIF
        IF(LGSMO3) THEN
          ALLOCATE(GSMO35(NFLEVG,NOBTOV))
          IF(LLP)WRITE(IU,9) 'GSMO35   ',SIZE(GSMO35),SHAPE(GSMO35)
        ENDIF
        IF(LGSMCLW) THEN
          ALLOCATE(GSMCLW5(NFLEVG,NOBTOV))
          IF(LLP)WRITE(IU,9) 'GSMCLW5  ',SIZE(GSMCLW5),SHAPE(GSMCLW5)
        ENDIF
        IF(LGSMCIW) THEN
          ALLOCATE(GSMCIW5(NFLEVG,NOBTOV))
          IF(LLP)WRITE(IU,9) 'GSMCIW5  ',SIZE(GSMCIW5),SHAPE(GSMCIW5)
        ENDIF
        IF(LGSMCC) THEN
          ALLOCATE(GSMCC5(NFLEVG,NOBTOV))
          IF(LLP)WRITE(IU,9) 'GSMCC5   ',SIZE(GSMCC5),SHAPE(GSMCC5)
        ENDIF

        ALLOCATE(GSSP5  (NOBTOV))
        IF(LLP)WRITE(IU,9) 'GSSP5    ',SIZE(GSSP5    ),SHAPE(GSSP5    )
        ALLOCATE(GSSTS5 (NOBTOV))
        IF(LLP)WRITE(IU,9) 'GSSTS5   ',SIZE(GSSTS5   ),SHAPE(GSSTS5   )
        ALLOCATE(GSSWS5 (NOBTOV))
        IF(LLP)WRITE(IU,9) 'GSSWS5   ',SIZE(GSSWS5   ),SHAPE(GSSWS5   )
        ALLOCATE(GSSSN5 (NOBTOV))
        IF(LLP)WRITE(IU,9) 'GSSSN5   ',SIZE(GSSSN5   ),SHAPE(GSSSN5   )
        ALLOCATE(GSSZ05 (NOBTOV))
        IF(LLP)WRITE(IU,9) 'GSSZ05   ',SIZE(GSSZ05   ),SHAPE(GSSZ05   )
        ALLOCATE(GSSWL5 (NOBTOV))
        IF(LLP)WRITE(IU,9) 'GSSWL5   ',SIZE(GSSWL5   ),SHAPE(GSSWL5   )
        IF(.NOT.LGSMU) THEN
          ALLOCATE(GSSUL5 (NOBTOV))
          IF(LLP)WRITE(IU,9) 'GSSUL5   ',SIZE(GSSUL5),SHAPE(GSSUL5)
        ENDIF
        IF(.NOT.LGSMV) THEN
          ALLOCATE(GSSVL5 (NOBTOV))
          IF(LLP)WRITE(IU,9) 'GSSVL5   ',SIZE(GSSVL5),SHAPE(GSSVL5)
        ENDIF

        ALLOCATE(GSCU5  (NOBSCA))
        IF(LLP)WRITE(IU,9) 'GSCU5    ',SIZE(GSCU5    ),SHAPE(GSCU5    )
        ALLOCATE(GSCV5  (NOBSCA))
        IF(LLP)WRITE(IU,9) 'GSCV5    ',SIZE(GSCV5    ),SHAPE(GSCV5    )
        ALLOCATE(GSCT5  (NOBSCA))
        IF(LLP)WRITE(IU,9) 'GSCT5    ',SIZE(GSCT5    ),SHAPE(GSCT5    )
        ALLOCATE(GSCQ5  (NOBSCA))
        IF(LLP)WRITE(IU,9) 'GSCQ5    ',SIZE(GSCQ5    ),SHAPE(GSCQ5    )
        ALLOCATE(GSCPS5 (NOBSCA))
        IF(LLP)WRITE(IU,9) 'GSCPS5   ',SIZE(GSCPS5   ),SHAPE(GSCPS5   )
        ALLOCATE(GSCTS5 (NOBSCA))
        IF(LLP)WRITE(IU,9) 'GSCTS5   ',SIZE(GSCTS5   ),SHAPE(GSCTS5   )
        ALLOCATE(GSCZ05 (NOBSCA))
        IF(LLP)WRITE(IU,9) 'GSCZ05   ',SIZE(GSCZ05   ),SHAPE(GSCZ05   )
      ENDIF

!    -------------------------------------------------------------------
!*          3. ARRAYS FOR OBSERVATION SETS (YOMOBSET) [NON (TOVS/SCATT)]
!              --------------------------------------

      ALLOCATE(MTYPOB (NMXSET))
      IF(LLP)WRITE(IU,9) 'MTYPOB   ',SIZE(MTYPOB   ),SHAPE(MTYPOB   )
      ALLOCATE(MLNSET (NMXSET))
      IF(LLP)WRITE(IU,9) 'MLNSET   ',SIZE(MLNSET   ),SHAPE(MLNSET   )
      ALLOCATE(MABNOB (NMXLEN,NMXSET))
      IF(LLP)WRITE(IU,9) 'MABNOB   ',SIZE(MABNOB   ),SHAPE(MABNOB   )
      ALLOCATE(RPREG (NMXSET,NMXLEN))
      IF(LLP)WRITE(IU,9) 'RPREG    ',SIZE(RPREG    ),SHAPE(RPREG    )

!    -------------------------------------------------------------------
!*          4. ARRAYS FOR TOVS/SATEM JO COST COMPUTATION (YOMTVRAD)
!              ----------------------------------------------------

!*       4.1   TOVS RADIANCE

      ALLOCATE(RADPRE(NLSAT))
      IF(LLP)WRITE(IU,9) 'RADPRE   ',SIZE(RADPRE   ),SHAPE(RADPRE   )
      ALLOCATE(O3CLRT(NLSAT))
      IF(LLP)WRITE(IU,9) 'O3CLRT   ',SIZE(O3CLRT   ),SHAPE(O3CLRT   )
      ALLOCATE(QMINRT(NLSAT))
      IF(LLP)WRITE(IU,9) 'QMINRT   ',SIZE(QMINRT   ),SHAPE(QMINRT   )
      ALLOCATE(TMAXRT(NLSAT))
      IF(LLP)WRITE(IU,9) 'TMAXRT   ',SIZE(TMAXRT   ),SHAPE(TMAXRT   )
      ALLOCATE(TMINRT(NLSAT))
      IF(LLP)WRITE(IU,9) 'TMINRT   ',SIZE(TMINRT   ),SHAPE(TMINRT   )
      ALLOCATE(MNRCH(NMXSOBT,NMXAREA))
      IF(LLP)WRITE(IU,9) 'MNRCH    ',SIZE(MNRCH    ),SHAPE(MNRCH    )
      ALLOCATE(MCHNUM(NMXTCHU,NMXSOBT,NMXAREA))
      IF(LLP)WRITE(IU,9) 'MCHNUM   ',SIZE(MCHNUM   ),SHAPE(MCHNUM   )
      ALLOCATE(VCOINV(NMXTCHU,NMXTCHU,NMXSOBT,NMXAREA))
      IF(LLP)WRITE(IU,9) 'VCOINV   ',SIZE(VCOINV   ),SHAPE(VCOINV   )

!*       4.2   SATEM DZ/PWC

      ALLOCATE(MNDZL  (NMXSOBT,NMXAREA))
      IF(LLP)WRITE(IU,9) 'MNDZL    ',SIZE(MNDZL    ),SHAPE(MNDZL    )
      ALLOCATE(MDZLNH (NDZLAY,NMXSOBT,NMXAREA))
      IF(LLP)WRITE(IU,9) 'MDZLNH   ',SIZE(MDZLNH   ),SHAPE(MDZLNH   )
      ALLOCATE(MDZLNL (NDZLAY,NMXSOBT,NMXAREA))
      IF(LLP)WRITE(IU,9) 'MDZLNL   ',SIZE(MDZLNL   ),SHAPE(MDZLNL   )
      ALLOCATE(VDZCOR (NDZLAY,NDZLAY,NMXSOBT,NMXAREA))
      IF(LLP)WRITE(IU,9) 'VDZCOR   ',SIZE(VDZCOR   ),SHAPE(VDZCOR   )
      ALLOCATE(OERRDZ (NDZLAY,2*JPSRET))
      IF(LLP)WRITE(IU,9) 'OERRDZ   ',SIZE(OERRDZ   ),SHAPE(OERRDZ   )
      ALLOCATE(MNPWCL (NMXSOBT,NMXAREA))
      IF(LLP)WRITE(IU,9) 'MNPWCL   ',SIZE(MNPWCL   ),SHAPE(MNPWCL   )
      ALLOCATE(MPWCLNH(NDZLAY,NMXSOBT,NMXAREA))
      IF(LLP)WRITE(IU,9) 'MPWCLNH  ',SIZE(MPWCLNH  ),SHAPE(MPWCLNH  )
      ALLOCATE(MPWCLNL(NDZLAY,NMXSOBT,NMXAREA))
      IF(LLP)WRITE(IU,9) 'MPWCLNL  ',SIZE(MPWCLNL  ),SHAPE(MPWCLNL  )

!    -------------------------------------------------------------------
!*          5. ARRAYS FOR "CONSTANT" FIELDS (YOMCTOBS)
!              ---------------------------------------

      IF (NOBTOT.GT.0) THEN
        ALLOCATE(ECALBE(NOBTOT))
        IF(LLP)WRITE(IU,9) 'ECALBE   ',SIZE(ECALBE   ),SHAPE(ECALBE   )
        ALLOCATE(ECEMIS(NOBTOT))
        IF(LLP)WRITE(IU,9) 'ECEMIS   ',SIZE(ECEMIS   ),SHAPE(ECEMIS   )
        ALLOCATE(ECOROG(NOBTOT))
        IF(LLP)WRITE(IU,9) 'ECOROG   ',SIZE(ECOROG   ),SHAPE(ECOROG   )
        ALLOCATE(ECPRWA(NOBTOT))
        IF(LLP)WRITE(IU,9) 'ECPRWA   ',SIZE(ECPRWA   ),SHAPE(ECPRWA   )
        ALLOCATE(ECCORI(NOBTOT))
        IF(LLP)WRITE(IU,9) 'ECCORI   ',SIZE(ECCORI   ),SHAPE(ECCORI   )
        ALLOCATE(ECLSMA(NOBTOT))
        IF(LLP)WRITE(IU,9) 'ECLSMA   ',SIZE(ECLSMA   ),SHAPE(ECLSMA   )
        ALLOCATE(ECVEGE(NOBTOT))
        IF(LLP)WRITE(IU,9) 'ECVEGE   ',SIZE(ECVEGE   ),SHAPE(ECVEGE   )
        ALLOCATE(ECDL(NOBTOT))
        IF(LLP)WRITE(IU,9) 'ECDL     ',SIZE(ECDL     ),SHAPE(ECDL     )
        ALLOCATE(ECDM(NOBTOT))
        IF(LLP)WRITE(IU,9) 'ECDM     ',SIZE(ECDM     ),SHAPE(ECDM     )
        ALLOCATE(ECPRSN(NOBTOT))
        IF(LLP)WRITE(IU,9) 'ECPRSN   ',SIZE(ECPRSN   ),SHAPE(ECPRSN   )
        ALLOCATE(ECCLITS(NOBTOT))
        IF(LLP)WRITE(IU,9) 'ECCLITS  ',SIZE(ECCLITS  ),SHAPE(ECCLITS  )
        ALLOCATE(ECCLITP(NOBTOT))
        IF(LLP)WRITE(IU,9) 'ECCLITP  ',SIZE(ECCLITP  ),SHAPE(ECCLITP  )
        ALLOCATE(ECCLIWS(NOBTOT))
        IF(LLP)WRITE(IU,9) 'ECCLIWS  ',SIZE(ECCLIWS  ),SHAPE(ECCLIWS  )
        ALLOCATE(ECCLIWP(NOBTOT))
        IF(LLP)WRITE(IU,9) 'ECCLIWP  ',SIZE(ECCLIWP  ),SHAPE(ECCLIWP  )
        ALLOCATE(ECCLISN(NOBTOT))
        IF(LLP)WRITE(IU,9) 'ECCLISN  ',SIZE(ECCLISN  ),SHAPE(ECCLISN  )
      ENDIF  
      IF (LSOLV.AND.NOBTOT.GT.0) THEN
        ALLOCATE(ECARG (NOBTOT))
        IF(LLP)WRITE(IU,9) 'ECARG    ',SIZE(ECARG    ),SHAPE(ECARG    )
        ALLOCATE(ECHV  (NOBTOT))
        IF(LLP)WRITE(IU,9) 'ECHV     ',SIZE(ECHV     ),SHAPE(ECHV     )
        ALLOCATE(ECSAB (NOBTOT))
        IF(LLP)WRITE(IU,9) 'ECSAB    ',SIZE(ECSAB    ),SHAPE(ECSAB    )
        ALLOCATE(ECZ0H (NOBTOT))
        IF(LLP)WRITE(IU,9) 'ECZ0H    ',SIZE(ECZ0H    ),SHAPE(ECZ0H    )
      ENDIF

!    -------------------------------------------------------------------
!*          6. ARRAYS FOR MODEL ERRORS FIELDS
!              ------------------------------

      IF (LCANARI.AND.NOBTOT.GT.0) THEN
        ALLOCATE(EMMZ (NFLEVG,NOBTOT))
        IF(LLP)WRITE(IU,9) 'EMMZ     ',SIZE(EMMZ),SHAPE(EMMZ)
        ALLOCATE(EMMH (NFLEVG,NOBTOT))
        IF(LLP)WRITE(IU,9) 'EMMH     ',SIZE(EMMH),SHAPE(EMMH)
        ALLOCATE(EMMST(NOBTOT))
        IF(LLP)WRITE(IU,9) 'EMMST    ',SIZE(EMMST),SHAPE(EMMST)
      ENDIF

!    -------------------------------------------------------------------
 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     
!    -------------------------------------------------------------------
      RETURN
      END SUBROUTINE SUALOBS
