      SUBROUTINE HLTOPBOT( KHOR, KLEV, KSTART, KSTOP,                   &
     &                     PTOTCOV, KAER, PAER,                        &
!    -- OUTPUT --
     &                   IABOT, IATOP, IABOT2, IATOP2, IABOT3, IATOP3,  &
     &                   ZAER2, ZAER3, ZAERO2D,                         &
     &                   ICLDBOT, ICLDTOP)


!     ==================================================================
!     Purpose:
!     --------
!     *TOPBOT* : Define top and bottom of cloud and aerosol layers for
!                hlradia and other routines which need this input 
!
!     Variable     Type         Content
!     ========     ====         =======
!
!     PTOTCOV      INPUT        3D cloud fraction
!     PAER         INPUT        Model level aerosol optical depths.
!     KAER         INPUT        Number of aerosol types (6).
!     KHOR         INPUT        Number of horizontal grid points pro-
!                               cessed at a time.
!     KLEV         INPUT        Number of vertical levels.
!     KSTART       INPUT        Starting index for horizontal loops.
!     KSTOP        INPUT        Ending index for horizontal loops.
!
!     ------------------------------------------------------------------
!
!     IABOT        OUTPUT       Bottom level of aerosol layer.
!     IATOP        OUTPUT       Top level of aerosol layer.
!     IABOT2       OUTPUT       Bottom level of aerosol layer below cloud,
!     IATOP2       OUTPUT       Top level of aerosol layer below cloud,
!     IABOT3       OUTPUT       Bottom level of aerosol layer above cloud,
!     IATOP3       OUTPUT       Top level of aerosol layer above cloud,
!     ZAER2        OUTPUT       Aerosol layer below cloud
!     ZAER3        OUTPUT       Aerosol layer above cloud
!     ZAERO2D      OUTPUT       Sum over KAER aerosol typed at each level
!     ICLDBOT      OUTPUT       Lowest cloud bottom level,
!     ICLDTOP      OUTPUT       Highest cloud top level
!
!     Author:      Laura Rontu,                               2014-11-09
!     -------

!     ==================================================================
!     1.    Declarations:
!     ==================================================================

USE PARKIND1  ,ONLY : JPIM , JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLSFORC, ONLY : LMUSCLFA, NMUSCLFA
USE YOERAD   , ONLY : YRERAD

       IMPLICIT NONE
      

!     ------------------------------------------------------------------
!     1.1   INPUT VARIABLES:
!     ------------------------------------------------------------------

      INTEGER(KIND=JPIM),INTENT(IN)   :: KAER
      INTEGER(KIND=JPIM),INTENT(IN)   :: KHOR 
      INTEGER(KIND=JPIM),INTENT(IN)   :: KLEV 
      INTEGER(KIND=JPIM),INTENT(IN)   :: KSTART 
      INTEGER(KIND=JPIM),INTENT(IN)   :: KSTOP 
      REAL   (KIND=JPRB),INTENT(IN)   :: PAER(KHOR,KLEV,KAER)
      REAL   (KIND=JPRB),INTENT(IN)   :: PTOTCOV(KHOR,KLEV)

!     ------------------------------------------------------------------
!     1.2   OUTPUT VARIABLES:
!     ------------------------------------------------------------------

      INTEGER(KIND=JPIM),INTENT(OUT)  :: IABOT(KHOR)
      INTEGER(KIND=JPIM),INTENT(OUT)  :: IATOP(KHOR)
      INTEGER(KIND=JPIM),INTENT(OUT)  :: IABOT2(KHOR)
      INTEGER(KIND=JPIM),INTENT(OUT)  :: IATOP2(KHOR)
      INTEGER(KIND=JPIM),INTENT(OUT)  :: IABOT3(KHOR)
      INTEGER(KIND=JPIM),INTENT(OUT)  :: IATOP3(KHOR)
      INTEGER(KIND=JPIM),INTENT(OUT)  :: ICLDBOT(KHOR)
      INTEGER(KIND=JPIM),INTENT(OUT)  :: ICLDTOP(KHOR)
      REAL   (KIND=JPRB),INTENT(OUT)  :: ZAER2(KHOR,KLEV,KAER)
      REAL   (KIND=JPRB),INTENT(OUT)  :: ZAER3(KHOR,KLEV,KAER)
      REAL   (KIND=JPRB),INTENT(OUT)  :: ZAERO2D(KHOR,KLEV)

!     ------------------------------------------------------------------
!     1.3   LOCAL VARIABLES:
!     ------------------------------------------------------------------

      REAL(KIND=JPRB),   PARAMETER    :: ZEPS=1.E-9 ! kg/m^2 = 1 µg/m^2
      REAL(KIND=JPRB)                 :: zout1(khor), zout2(khor)
      REAL(KIND=JPRB)                 :: ZAERO2D2(KHOR,KLEV),ZAERO2D3(KHOR,KLEV)
      INTEGER(KIND=JPIM)              :: JA
      INTEGER(KIND=JPIM)              :: JK, JKM1, JKP1
      INTEGER(KIND=JPIM)              :: JL
      LOGICAL                         :: LBOTFOUND

REAL(KIND=JPRB)    :: ZHOOK_HANDLE      
IF (LHOOK) CALL DR_HOOK('HLTOPBOT',0,ZHOOK_HANDLE)

ASSOCIATE(NAER=>YRERAD%NAER)

      DO JL=KSTART,KSTOP 

!     Calculate cloud layer boundaries
!     ================================
      
         icldbot(jl)=1
         icldtop(jl)=klev+1

         DO JK=1,KLEV
            IF( (ptotcov(jl,jk) > 0.01_JPRB).AND. &
                (icldtop(jl) > klev) ) icldtop(jl)=jk
            jkm1=MAX(1,jk-1)          
!            jkp1=jk+1          
            IF ( (ptotcov(jl,jkm1) > 0.01).AND. &
                 (ptotcov(jl,jk)   < 0.01 .OR.  &
                 (jk==klev .AND. .not.lbotfound)) ) then
                 icldbot(jl)=jk
                 lbotfound=.true.
            endif
         ENDDO
!         old:
!            IF( (ptotcov(jl,jk) > 0.01_JPRB).AND.(icldtop(jl) > klev) ) THEN
!              icldtop(jl)=jk
!            ENDIF
!            jkm1=MAX(1,jk-1)          
!            IF ( (ptotcov(jl,jk) < 0.01).AND.(ptotcov(jl,jkm1) > 0.01) ) THEN
!                icldbot(jl)=jk-1
!            ENDIF
!         ENDDO
!old         
         do jk=klev,1,-1
            if (icldbot(jl).lt.icldtop(jl) ) icldtop(jl)=icldbot(jl)-1_jpim
            icldtop(jl)=min( max( icldtop(jl), 1_jpim ),klev+1 )
            icldbot(jl)=max( icldbot(jl), icldtop(jl) )
            if (icldtop(jl) == klev+1) icldtop(jl)=1_jpim
         enddo

!     Prepare new aerosol field ( zaer2, iatop2, iabot3 ) 
!     for computations below lowest cloud base 
!     Prepare new aerosol field ( zaer3, iatop3, iabot3 )  
!     for computations above highest cloud top
!     ---------------------------------------------------

      do ja = 1,kaer
        do jk=1,klev
            zaer2(jl,jk,ja)=paer(jl,jk,ja)
            zaer3(jl,jk,ja)=paer(jl,jk,ja)
            if( jk < icldbot(jl) +1 .or. icldbot(jl) == 1) zaer2(jl,jk,ja)=0._jprb
            if( jk > icldtop(jl) -1 .or. icldtop(jl) == klev) zaer3(jl,jk,ja)=0._jprb
        enddo 
      enddo 

!     Prepare aerosol 2D-arrays by summation over aerosol type
!     --------------------------------------------------------

      do jk=1,klev
           zaero2d(jl,jk)=0._jprb
           zaero2d2(jl,jk)=0._jprb
           zaero2d3(jl,jk)=0._jprb
      enddo 

      do ja=1,kaer
        do jk=1,klev
           zaero2d(jl,jk)=zaero2d(jl,jk) + paer(jl,jk,ja)  
           zaero2d2(jl,jk)=zaero2d2(jl,jk) + zaer2(jl,jk,ja)  
           zaero2d3(jl,jk)=zaero2d3(jl,jk) + zaer3(jl,jk,ja)  
        enddo  
      enddo 

!     Calculate aerosol layer boundaries
!     ----------------------------------

      IF (NAER < 1) THEN
         IABOT(JL)=1
         IATOP(JL)=KLEV
      ELSE
         IABOT(JL) = KLEV
         IATOP(JL) = KLEV+1
         DO JK=1,KLEV          
            IF ( (ZAERO2D(JL,JK) > ZEPS).AND.(IATOP(JL) > KLEV) ) THEN
               IATOP(JL)=JK
            ENDIF
            JKM1=MAX(1,JK-1)
            IF ( (ZAERO2D(JL,JK) < ZEPS).AND.(ZAERO2D(JL,JKM1) > ZEPS) ) THEN
               IABOT(JL)=JK-1
            ENDIF
         ENDDO
         do jk=klev,1,-1
            if (iabot(jl).lt.iatop(jl) ) iatop(jl)=iabot(jl)-1_jpim
            iatop(jl)=min( max( iatop(jl), 1_jpim ),klev+1)
            iabot(jl)=max( iabot(jl), iatop(jl))
            if (iatop(jl) == klev+1) iatop(jl)=1_jpim
         enddo

         IABOT2(JL) = KLEV
         IATOP2(JL) = KLEV+1
         DO JK=1,KLEV          
            IF ((ZAERO2D2(JL,JK) > ZEPS).AND.(IATOP2(JL) > KLEV) ) THEN
                 IATOP2(JL)=JK
            ENDIF
            JKM1=MAX(1,JK-1)          
            IF ((ZAERO2D2(JL,JK) < ZEPS).AND.(ZAERO2D2(JL,JKM1) > ZEPS) ) THEN
                 IABOT2(JL)=JK-1
            ENDIF
         ENDDO
         do jk=klev,1,-1
            if (iabot2(jl).lt.iatop2(jl) ) iatop2(jl)=iabot2(jl) !-1_jpim
            iatop2(jl)=min( max( iatop2(jl), 1_jpim ),klev+1)
            iabot2(jl)=max( iabot2(jl), iatop2(jl))
            if (iatop2(jl) == klev+1) iatop2(jl)=1_jpim
         enddo

         IABOT3(JL) = KLEV
         IATOP3(JL) = KLEV+1

         DO JK=1,KLEV          
            IF ((ZAERO2D3(JL,JK) > ZEPS).AND.(IATOP3(JL) > KLEV) ) THEN
                 IATOP3(JL)=JK
            ENDIF
            JKM1=MAX(1,JK-1)          
            IF ((ZAERO2D3(JL,JK) < ZEPS).AND.(ZAERO2D3(JL,JKM1) > ZEPS) ) THEN
                 IABOT3(JL)=JK-1
            ENDIF
         ENDDO
         do jk=klev,1,-1
            if (iabot3(jl).lt.iatop3(jl) ) iatop3(jl)=iabot3(jl) !-1_jpim
            iatop3(jl)=min( max( iatop3(jl), 1_jpim ),klev+1)
            iabot3(jl)=max( iabot3(jl), iatop3(jl) )
            if (iatop3(jl) == klev+1) iatop3(jl)=1_jpim
         enddo
      ENDIF

!     -----------------------------------------------------------------
!     Make appropriate constraints on
!     iabot, iabot2, iabot3, iatop, iatop2, iatop3
!     with respect to cloud top and bottom     
!     -----------------------------------------------------------------

!         if (.not.(icldbot(jl)==1_jpim.and.icldtop(jl)==1)) then
            iabot (jl)= min( max( iabot(jl),  2_jpim ), klev )
            iabot2(jl)= min( max( iabot2(jl), icldbot(jl) +1_jpim), klev )
            iabot3(jl)= max( min( iabot3(jl), icldtop(jl) -1_jpim), 2_jpim )
            iatop (jl)= max( min( iatop(jl),  iabot(jl)), 2_jpim )
            iatop2(jl)= min( max( iatop2(jl), icldbot(jl)+ 1_jpim ), klev)
            iatop3(jl)= max( min( iatop3(jl), icldtop(jl)- 1_jpim ), 2_jpim)
!         endif
       
      ENDDO !of JL over everything   

      IF (LMUSCLFA) THEN
         zout1=1._JPRB*icldtop
         zout2=1._JPRB*icldbot
         CALL ECR1D(NMUSCLFA,'ICLDTOP',zout1,1,1)
         CALL ECR1D(NMUSCLFA,'ICLDBOT',zout2,1,1)
         zout1=1._JPRB*iatop
         zout2=1._JPRB*iabot
         CALL ECR1D(NMUSCLFA,'IATOP',zout1,1,1)
         CALL ECR1D(NMUSCLFA,'IABOT',zout2,1,1)
         zout1=1._JPRB*iatop2
         zout2=1._JPRB*iabot2
         CALL ECR1D(NMUSCLFA,'IATOP2',zout1,1,1)
         CALL ECR1D(NMUSCLFA,'IABOT2',zout2,1,1)
         zout1=1._JPRB*iatop3
         zout2=1._JPRB*iabot3
         CALL ECR1D(NMUSCLFA,'IATOP3',zout1,1,1)
         CALL ECR1D(NMUSCLFA,'IABOT3',zout2,1,1)

         CALL WRSCMR(NMUSCLFA,'ZAER2-1',ZAER2(:,:,1),KHOR,KLEV)
         CALL WRSCMR(NMUSCLFA,'ZAER2-2',ZAER2(:,:,2),KHOR,KLEV)
         CALL WRSCMR(NMUSCLFA,'ZAER2-3',ZAER2(:,:,3),KHOR,KLEV)
         CALL WRSCMR(NMUSCLFA,'ZAER2-4',ZAER2(:,:,4),KHOR,KLEV)
         CALL WRSCMR(NMUSCLFA,'ZAER2-5',ZAER2(:,:,5),KHOR,KLEV)
         CALL WRSCMR(NMUSCLFA,'ZAER2-6',ZAER2(:,:,6),KHOR,KLEV)

         CALL WRSCMR(NMUSCLFA,'ZAER3-1',ZAER3(:,:,1),KHOR,KLEV)
         CALL WRSCMR(NMUSCLFA,'ZAER3-2',ZAER3(:,:,2),KHOR,KLEV)
         CALL WRSCMR(NMUSCLFA,'ZAER3-3',ZAER3(:,:,3),KHOR,KLEV)
         CALL WRSCMR(NMUSCLFA,'ZAER3-4',ZAER3(:,:,4),KHOR,KLEV)
         CALL WRSCMR(NMUSCLFA,'ZAER3-5',ZAER3(:,:,5),KHOR,KLEV)
         CALL WRSCMR(NMUSCLFA,'ZAER3-6',ZAER3(:,:,6),KHOR,KLEV)

      ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('HLTOPBOT',1,ZHOOK_HANDLE)
END SUBROUTINE HLTOPBOT

