      SUBROUTINE EINCLIB

      USE YOMCLI   , ONLY : NPINT    ,NDATX    ,NDATY
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDGUN    ,
     &            NDGUX    ,NDLUN    ,NDLUX    ,NDLON    ,NDLSM    ,
     &            NFLEV    ,NMSMAX   ,NSMAX    ,NSEFRE   ,NSPEC2
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : NSTAGP
      USE YOMSTA   , ONLY : STPRE
      USE YOMCST   , ONLY : RNAVO    ,RMD      ,RMO3
      USE YOMLAP   , ONLY : NSPINDX
      USE YEMGEO   , ONLY : EDELX    ,EDELY    ,LBIPX     ,LBIPY  
      USE PTRSPOR  , ONLY : XRNM     ,XREV

#ifdef DOC
!**** *EINCLIB*

!     PURPOSE.
!     --------

!      Horizontal and vertical interpolation of the fields used in the 
!      linear photochemical parameterization od ozone; biperiodization;
!      spectral fit.

!**   INTERFACE.
!     ----------

!     CALL EINCLIB

!     METHOD.
!     -------

!      The fields are read on units 11,12,...,22 (one unit per month).
!      They are interpolated on the gaussian grid.
!      Then they are interpolated linearly in pressure
!      Finally they are written on Arpege file units 41,42,...,52

!     EXTERNALS.
!     ----------

!     
!     FAITOU
!     CCHIEN
!     EINTER8
!     INTRV2
!     EGEO923
!     EBIEN
!     ETIBIHI
!     FAIENC
!     LFILAF
!     FAIRME

!     AUTHORS.
!     --------

!         Z.Bencetic Klaic, SEP 98
!                from INCLIB (M. Deque, JAN 91)
!                and EINCLI1 (L. Gerard, MAY 97)  

!     MODIFICATIONS.
!     --------------
!         D. Giard 98-12-08 YOMCLI instead of PARAMETER, new biper.
#endif

      IMPLICIT LOGICAL(L)
      
!*    Source grid description
!       NDATY/IPLAT : Number of latitudes (must be even)
!       NDATX/IPLON : Number of longitudes
!       JPNIV/IPNIV : Number of pressure levels
!       JPNCH/IPNCH : Number of fields
!       JPBY : 2 when (E)INTER2 or (E)INTER8 are used (NDATY even)
!              1 when (E)INTER4 or (E)INTER5 are used (NDATY odd, not coded)
!
!*    Successive versions :
!                NDATY=31,NDATX=2,JPNIV=32,JPNCH=7
!                NDATY=36,NDATX=2,JPNIV=40,JPNCH=7
!                NDATY=64,NDATX=2,JPNIV=26,JPNCH=7

      PARAMETER(JPNIV=26,JPNCH=7,JPBX=2,JPBY=2,JPNMOI=12,JPLEV=100)

! Input data
      REAL,ALLOCATABLE :: ZFLD (:,:,:),ZPD(:,:,:),ZAUX(:,:)
! Interpolated fields (C+I)
      REAL ZC((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1),JPNIV)
     &    ,ZP((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1),JPNIV)
     &    ,ZS((NDGUX-NDGUN+1)*(NDLUX-NDLUN+1),NFLEV)
! Output fields (C+I+E or spectral)
      REAL ZWR(NDLON*NDGL),ZRNM(NSPEC2)      
! Scaling factors
      REAL ZSCALE(JPNCH)
                  
      CHARACTER CLSUFF(JPNCH)*20,CLNOMC*16,CLNOMF*14,CLCOM*2,CLPR*1

!     ------------------------------------------------------------------

!*    1. SET INITIAL VALUES.
!        -------------------

!     Grids
	
      IXFING=NDLUX-NDLUN+1
      IYFING=NDGUX-NDGUN+1  
      ITFING=IXFING*IYFING 

      ICO=NPINT*NPINT
      INJQ=NDGL*NPINT
      INIQ=NDLON*NPINT
      IDATX=NDATX+2*JPBX
      IDATY=NDATY+2*JPBY
      ILEND=NDATX*NDATY

      CALL EGEO923

!     Arpege fields identifiers and scaling

      DO JC=1,JPNCH
        WRITE(UNIT=CLSUFF(JC),FMT='(''OZONE.A'',I1)') JC
        ZSCALE(JC)=1.
        IF (JC.EQ.1.OR.JC.EQ.2.OR.JC.EQ.5) ZSCALE(JC)=RMO3/RMD
        IF (JC.EQ.6)                       ZSCALE(JC)=RMO3*10./RNAVO
        IF (JC.EQ.7)                       ZSCALE(JC)=.1*RNAVO/RMD
      ENDDO
      CLPR='S'

!     ARPEGE files
                  
      ZEPS=1.E-06
      INUM=3
      IREP=0
      CLNOMC='Const.Clim.Surfa'
      ITYPTR=-NMSMAX
      ITRONC=NSMAX
      LLIMST=.TRUE.
      INIMES=1
      INBARI=0
      INBARP=NFLEV*JPNCH

!     ------------------------------------------------------------------
!*
!     2. LOOP ON THE MONTH.
!        ------------------


      DO JMOIS=1,JPNMOI

!     Open Arpege file and check geometry

        WRITE (UNIT=CLNOMF,FMT='(''Const.Clim.'',I2.2)') JMOIS
        CALL FAITOU(IREP,INUM,.TRUE.,CLNOMF,'OLD',.TRUE.,LLIMST,
     &              INIMES,INBARP,INBARI,CLNOMC)

        IINF=-1
        CALL CCHIEN(CLNOMC,INUM,IINF)
  
!     Open and check Source files

        INSOUR=10+JMOIS
        OPEN(INSOUR,FORM='UNFORMATTED')
        ILCOM=0
        CLCOM=' '
        READ(INSOUR) IPNCH
        WRITE(NULOUT,FMT='('' IPNCH '',I3)') IPNCH
        IF (IPNCH.GT.JPNCH) CALL ABOR1('EINCLIB: TOO MANY FIELDS !')

!     Loop on the fields

        DO JCH=1,IPNCH

!     Read field characteristics

          READ(INSOUR) ICH,IPNIV,IPLAT,IPLON

          WRITE(NULOUT,FMT=
     &      '('' ICH'',I3,'' IPNIV'',I3,'' IPLAT'',I4,'' IPLON'',I4)')
     &      ICH,IPNIV,IPLAT,IPLON

          IF (IPNIV.NE.JPNIV.OR.IPLAT.NE.NDATY.OR.IPLON.NE.NDATX) THEN
            WRITE(NULOUT,FMT=
     &        '('' ICH'',I3,'' JPNIV'',I3,'' NDATY'',I4,'' NDATX'',I4)')
     &        ICH,JPNIV,NDATY,NDATX
            CALL ABOR1('EINCLIB: BAD SIZE OF INPUT FIELDS !')
          ENDIF

!     Read pressure levels (the same for all fields and months).

          ALLOCATE ( ZAUX (NDATY,JPNIV))
          READ (INSOUR) ZAUX

          IF (JCH.EQ.1.AND.JMOIS.EQ.1) THEN

            ALLOCATE (  ZPD (IDATX,IDATY,JPNIV) )

            DO JL=1,JPNIV
              DO JJ=1+JPBY,NDATY+JPBY
                DO JI=1+JPBX,NDATX+JPBX
                  IZ=JJ-JPBY
                  ZPD(JI,JJ,JL)=ZAUX(IZ,JL)
               ENDDO
              ENDDO
            ENDDO

          ENDIF

          DEALLOCATE ( ZAUX )

!     Read field at each pressure level.

          ALLOCATE ( ZFLD (IDATX,IDATY,JPNIV) )
          ALLOCATE ( ZAUX (ILEND,1))

          DO JL=1,JPNIV

            READ (INSOUR) ZAUX

            DO JI=1+JPBX,NDATX+JPBX
              DO JJ=1+JPBY,NDATY+JPBY
                IZ=(JI-JPBX)+(JJ-1-JPBY)*NDATX
                ZFLD(JI,JJ,JL)=ZAUX(IZ,1)*ZSCALE(JCH)
              ENDDO
            ENDDO

          ENDDO

          DEALLOCATE ( ZAUX )

!        Horizontal interpolation (4 points)

          IF(JCH.EQ.1.AND.JMOIS.EQ.1)THEN
            CALL EINTER8(ZPD,IDATY,IDATX,IPNIV,ZP,IYFING,IXFING,ITFING,
     &                   EDELX,EDELY,NPINT,ICO,NULOUT)
          ENDIF
   
          ILEN=IXFING*IYFING
          ILEN1=ILEN
          CALL EINTER8(ZFLD,IDATY,IDATX,IPNIV,ZC,IYFING,IXFING,ITFING,
     &                 EDELX,EDELY,NPINT,ICO,NULOUT)

!        Vertical interpolation (linear in pressure)

          CALL INTRV2(ZC,ZS,ITFING,IPNIV,NFLEV,ZP,STPRE,ITFING,ITFING)

          DO JL=1,NFLEV

!        Biperiodization, spectral fit then writing
            IF (LOZSP) THEN

              ZMAXI=-1E30
              ZMINI= 1E30
              DO J=1,ITFING
                ZWR(J)=ZS(J,JL)
                IF (ZMAXI.LT.ZS(J,JL)) ZMAXI=ZS(J,JL)
                IF (ZMINI.GT.ZS(J,JL)) ZMINI=ZS(J,JL)
              ENDDO

              WRITE(NULOUT,*) 'ARRAY: OZONE   LEVEL:',JL,'  FIELD:',JCH
              WRITE(NULOUT,*) ' MAXIMUM VALUE: ', ZMAXI
              WRITE(NULOUT,*) ' MINIMUM VALUE: ', ZMINI
	      
              LLBI=.TRUE.
              LLWR=.FALSE.
              CALL EBICLI(1,JL,CLPR,CLSUFF(JCH),INUM,ZWR,LLBI,LLWR)
      
              DO JY=1,NDGL
                DO JX=1,NDLON
                  XREV(JX+NSTAGP(JY))=ZWR((JY-1)*NDLON+JX)
                ENDDO
              ENDDO
	      
              CALL EREESPESM(1,1,ZRNM,XREV)
            
              DO JS=1,NSEFRE
                XRNM(JS)=ZRNM(NSPINDX(JS))
              ENDDO
      
              CALL FAIENC(IREP,INUM,CLPR,JL,CLSUFF(JCH),XRNM,.TRUE.)

!        Biperiodization and writing

            ELSE

              DO J=1,ITFING
                ZWR(J)=ZS(J,JL)
              ENDDO

              LLBI=.TRUE.
              LLWR=.TRUE.
              CALL EBICLI(1,JL,CLPR,CLSUFF(JCH),INUM,ZWR,LLBI,LLWR)

            ENDIF

          ENDDO

        ENDDO

        IF(JMOIS.EQ.1)THEN
          CALL LFILAF (IREP,INUM,.TRUE.)
          LLIMST=.FALSE.
        ENDIF
        CALL FAIRME (IREP,INUM,'KEEP')

        CLOSE(INSOUR)

      ENDDO

      RETURN
      END SUBROUTINE EINCLIB
