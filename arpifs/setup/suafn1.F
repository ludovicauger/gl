      SUBROUTINE SUAFN1


      USE PARFPOS  , ONLY : JPOS3DF  ,JPOS2DF  ,JPOSPHY  ,JPOSCFU  ,
     &            JPOSXFU  ,JPOSSCVA
      USE YOMGRB   , ONLY : NGRBZ    ,NGRBT    ,NGRBU    ,NGRBV    ,
     &            NGRBQ    ,NGRBSP   ,NGRBW    ,NGRBTCW  ,NGRBTCWV ,
     &            NGRBVO   ,NGRBSTL1 ,NGRBSWL1 ,NGRBSD   ,NGRBLSP  ,
     &            NGRBCP   ,NGRBSF   ,NGRBBLD  ,NGRBSSHF ,NGRBSLHF ,
     &            NGRBCHAR ,NGRB149  ,NGRB150  ,NGRBMSL  ,NGRBLNSP ,
     &            NGRB153  ,NGRB154  ,NGRBD    ,NGRBR    ,NGRB159  ,
     &            NGRBSDOR ,NGRBISOR ,NGRBANOR ,NGRBSLOR ,NGRBTCC  ,
     &            NGRB10U  ,NGRB10V  ,NGRB2T   ,NGRB2D   ,NGRBSSRD ,
     &            NGRBSTL2 ,NGRBSWL2 ,NGRBLSM  ,NGRBSR   ,NGRBAL   ,
     &            NGRBSTRD ,NGRBSSR  ,NGRBSTR  ,NGRBTSR  ,NGRBTTR  ,
     &            NGRBEWSS ,NGRBNSSS ,NGRBE    ,NGRBSTL3 ,NGRBSWL3 ,
     &            NGRBCCC  ,NGRBLCC  ,NGRBMCC  ,NGRBHCC  ,NGRB189  ,
     &            NGRB194  ,NGRBLGWS ,NGRBMGWS ,NGRBGWD  ,NGRBSRC  ,
     &            NGRBVEG  ,NGRBMX2T ,NGRBMN2T ,NGRBRO   ,NGRBTCO3 ,
     &            NGRB207  ,NGRB208  ,NGRB209  ,NGRB210  ,NGRB211  ,
     &            NGRB212  ,NGRB213  ,NGRB214  ,NGRB215  ,NGRB216  ,
     &            NGRB217  ,NGRB218  ,NGRB219  ,NGRB220  ,NGRB221  ,
     &            NGRB222  ,NGRB223  ,NGRB224  ,NGRB225  ,NGRB226  ,
     &            NGRB227  ,NGRBIEWS ,NGRBINSS ,NGRBISHF ,NGRBIE   ,
     &            NGRBASQ  ,NGRBLSRH ,NGRBSKT  ,NGRBSTL4 ,NGRBSWL4 ,
     &            NGRBTSN  ,NGRBCSF  ,NGRBLSF  ,NGRB241  ,NGRB242  ,
     &            NGRBFAL  ,NGRBFSR  ,NGRBFLSR ,NGRBCLWC ,NGRBCIWC ,
     &            NGRBCC   ,NGRB249
      USE YOMAFN 
      USE YOMCT0B  , ONLY : LECMWF

#ifdef DOC

!**** *SUAFN1*  - INITIALIZE ARPEGE FIELD DESCRIPTORS: DEFAULT VALUES

!     PURPOSE.
!     --------
!        SETS DEFAULT VALUES.

!**   INTERFACE.
!     ----------
!       *CALL* *SUAFN1*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS
!        --------------------
!        See #include below.

!     METHOD.
!     -------
!        See documentation about FULL-POS.

!     EXTERNALS.
!     ----------
!      No external.
!      Called by SUAFN.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        K. YESSAD after routine SUAFN of RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 97-09-03
!        Modified by K. YESSAD and R. EL KHATIB (97-10-21):
!         - add NH and ISBA fields already introduced in AL07.
!        Modified by D. Giard (97-12-16) - frozen soil water
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)


!     ------------------------------------------------------------------

!        1. Dynamics DYN3D (upper fields):

      C1NAM3=" "
      DO JJ=1, JPOS3DF
        NBIT3DS(JJ)=24
      ENDDO

      IF (LECMWF) THEN

        CNZ  ='GEOPOTENTIAL'
        CNT  ='TEMPERATURE '
        CNU  ='U-VELOCITY  '
        CNV  ='V-VELOCITY  '
        CNQ  ='SPECIFIC.HUM'
        CNR  ='RELATIVE_HUM'
        CNS  ='CLOUDICECONT'
        CNVV ='VERTVELOCITY'
        CNVOR='VORTICITY   '
        CNDIV='DIVERGENCE  '
        CNTH ='TEMPE_POTENT'
        CNPSI='POT.VITESSE '
        CNKHI='FONC.COURANT'
        CNW  ='CLOUDLIQ.WAT'
        CNTPW='THETA_PRIM_W'
        CNCLF='CLOUD_COVER '
        CNWND='WIND_VELOCIT'
        CNETH='THETA_EQUIVA'
        CNABS='ABS_VORTICIT'
        CNSTD='STRET_DEFORM'
        CNSHD='SHEAR_DEFORM'
        CNPV ='POT_VORTICIT'
        CNWPV='WET_VORTICIT'
        DO JVAR=1,JPOSSCVA
          WRITE(CNSCVA(JVAR),'(''SCALAIRE.'',I3.3)') JVAR
        ENDDO
        CNP  ='PRESSURE    '
        CNPD ='PRESS.DEPART'
        CNVD ='VERTIC.DIVER'
        CNVW ='VERT.VELOCIT'
        CNUA1='UPPER_AIR.01'
        CNUA2='UPPER_AIR.02'
        CNUA3='UPPER_AIR.03'
        CNUA4='UPPER_AIR.04'
        CNUA5='UPPER_AIR.05'
        CNUA6='UPPER_AIR.06'
        CNUA7='UPPER_AIR.07'
        CNUA8='UPPER_AIR.08'
        CNUA9='UPPER_AIR.09'
        CNUA10='UPPER_AIR.10'
        CNUA11='UPPER_AIR.11'
        CNUA12='UPPER_AIR.12'
        CNUA13='UPPER_AIR.13'
        CNUA14='UPPER_AIR.14'
        CNUA15='UPPER_AIR.15'
        CNUA16='UPPER_AIR.16'

        NBZ  =24
        NBT  =24
        NBU  =24
        NBV  =24
        NBQ  =24
        NBR  =24
        NBS  =24
        NBVV =24
        NBVOR=24
        NBDIV=24
        NBTH =24
        NBPSI=24
        NBKHI=24
        NBW  =24
        NBTPW=24
        NBCLF=24
        NBWND=24
        NBETH=24
        NBABS=24
        NBSTD=24
        NBSHD=24
        NBPV =24
        NBWPV=24
        DO JVAR=1,JPOSSCVA
          NBSCVA(JVAR)=24
        ENDDO
        NBP  =24
        NBPD =24
        NBVD =24
        NBVW =24
        NBUA1=24
        NBUA2=24
        NBUA3=24
        NBUA4=24
        NBUA5=24
        NBUA6=24
        NBUA7=24
        NBUA8=24
        NBUA9=24
        NBUA10=24
        NBUA11=24
        NBUA12=24
        NBUA13=24
        NBUA14=24
        NBUA15=24
        NBUA16=24

        MNAM3DS(1) = NGRBZ   
        MNAM3DS(2) = NGRBT
        MNAM3DS(3) = NGRBU   
        MNAM3DS(4) = NGRBV
        MNAM3DS(5) = NGRBQ
        MNAM3DS(6) = NGRBR
        MNAM3DS(7) = NGRBCIWC
        MNAM3DS(8) = NGRBW
        MNAM3DS(9) = NGRBVO
        MNAM3DS(10)= NGRBD
        MNAM3DS(11)= NGRB223
        MNAM3DS(12)= NGRB224
        MNAM3DS(13)= NGRB225
        MNAM3DS(14)= NGRBCLWC
        MNAM3DS(15)= NGRB227
        MNAM3DS(16)= NGRBCC
        MNAM3DS(22)= NGRB226
!       MNAM3DS(23) to MNAM3DS(30) = ???
        MNAM3DS(31)= NGRB207
        MNAM3DS(32)= NGRB208
        MNAM3DS(33)= NGRB209
        MNAM3DS(34)= NGRB210
        MNAM3DS(35)= NGRB211
        MNAM3DS(36)= NGRB212
        MNAM3DS(37)= NGRB213
        MNAM3DS(38)= NGRB214
        MNAM3DS(39)= NGRB215
        MNAM3DS(40)= NGRB216
        MNAM3DS(41)= NGRB217
        MNAM3DS(42)= NGRB218
        MNAM3DS(43)= NGRB219
        MNAM3DS(44)= NGRB220
        MNAM3DS(45)= NGRB221
        MNAM3DS(46)= NGRB222

      ELSE

        CNZ  ="GEOPOTENTIEL"
        CNT  ="TEMPERATURE "
        CNU  ="VENT_ZONAL  "
        CNV  ="VENT_MERIDIE"
        CNQ  ="HUMI.SPECIFI"
        CNR  ="HUMI_RELATIV"
        CNS  ="SOLID_WATER "
        CNVV ="VITESSE_VERT"
        CNVOR="VORTICITY   "
        CNDIV="DIVERGENCE  "
        CNTH ="TEMPE_POTENT"
        CNPSI="POT.VITESSE "
        CNKHI="FONC.COURANT"
        CNW  ="LIQUID_WATER"
        CNTPW="THETA_PRIM_W"
        CNCLF="CLOUD_FRACTI"
        CNWND="WIND_VELOCIT"
        CNETH="THETA_EQUIVA"
        CNABS="ABS_VORTICIT"
        CNSTD="STRET_DEFORM"
        CNSHD="SHEAR_DEFORM"
        CNPV ="POT_VORTICIT"
        CNWPV="WET_VORTICIT"
        DO JVAR=1,JPOSSCVA
          WRITE(CNSCVA(JVAR),'(''SCALAIRE.'',I3.3)') JVAR
        ENDDO
        CNP  ="PRESSURE    "
        CNPD ='PRESS.DEPART'
        CNVD ='VERTIC.DIVER'
        CNVW ='VERT.VELOCIT'
        CNUA1="UPPER_AIR.01"
        CNUA2="UPPER_AIR.02"
        CNUA3="UPPER_AIR.03"

        NBZ  =24
        NBT  =24
        NBU  =24
        NBV  =24
        NBQ  =24
        NBR  =24
        NBS  =24
        NBVV =24
        NBVOR=24
        NBDIV=24
        NBTH =24
        NBPSI=24
        NBKHI=24
        NBW  =24
        NBTPW=24
        NBCLF=24
        NBWND=24
        NBETH=24
        NBABS=24
        NBSTD=24
        NBSHD=24
        NBPV =24
        NBWPV=24
        DO JVAR=1,JPOSSCVA
          NBSCVA(JVAR)=24
        ENDDO
        NBP  =24
        NBPD =24
        NBVD =24
        NBVW =24
        NBUA1=24
        NBUA2=24
        NBUA3=24

      ENDIF

!     ------------------------------------------------------------------

!        2. Dynamics DYN2D (surface fields):

      C1NAM2=" "
      DO JJ=1, JPOS2DF
        NBIT2DS(JJ)=24
      ENDDO

      IF (LECMWF) THEN

        CNSP ='SURFACEPRESSURE '
        CNMSL='MSLPRESSURE     '
        CNFIS='SPECSURFGEOPOTEN'
        CNGM ='MAP_FACTOR      '
        CNFOL='TROPO_FOLD_INDIC'
        CNSU1='SURF2D.01       '
        CNSU2='SURF2D.02       '
        CNSU3='SURF2D.03       '
        CNSU4='SURF2D.04       '
        CNSU5='SURF2D.05       '
        CNWWS='SURFVERT.VELOCIT'
        CNLNSP='LOG.SURF.PRESS '

        MNAM2DS(1) = NGRBSP
        MNAM2DS(2) = NGRBMSL
        MNAM2DS(3) = NGRBZ
        MNAM2DS(4) = 126
        MNAM2DS(5) = 125
        MNAM2DS(6) = 124
        MNAM2DS(7) = 123
        MNAM2DS(8) = 122
        MNAM2DS(9) = 121
        MNAM2DS(10)= 120
!       MNAM2DS(11)= ??? (grib code for surf vertical velocity)
        MNAM2DS(12)= NGRBLNSP

        NBSP =24
        NBMSL=24
        NBFIS=24
        NBGM =24
        NBFOL=24
        NBSU1=24
        NBSU2=24
        NBSU3=24
        NBSU4=24
        NBSU5=24
        NBWWS=24
        NBLNSP=24

      ELSE

        CNSP ="SURFPRESSION    "
        CNMSL="MSLPRESSURE     "
        CNFIS="SPECSURFGEOPOTEN"
        CNGM ="MAP_FACTOR      "
        CNFOL="TROPO_FOLD_INDIC"
        CNSU1="JETVENT_ZONAL   "
        CNSU2="JETVENT_MERIDIEN"
        CNSU3="JETPRESSURE     "
        CNSU4="ICAOTROP.PRESSUR"
        CNSU5="ICAOTROP.TEMPERA"
        CNWWS='SURFVERT.VELOCIT'

        NBSP =24
        NBMSL=24
        NBFIS=24
        NBGM =24
        NBFOL=24
        NBSU1=24
        NBSU2=24
        NBSU3=24
        NBSU4=24
        NBSU5=24
        NBWWS=24

      ENDIF

!     ------------------------------------------------------------------

!        3. Physics:

      IF (LECMWF) THEN

        C1NAMP=' '
        DO JJ=1, JPOSPHY
          NVECPDS(JJ)=0
          NITMPDS(JJ)=1
          NBITPDS(JJ)=24
        ENDDO
        CNLSM  ='SURFIND.TERREMER'
        NITMPDS(1)=0
        CNGFIS ='SURFGEOPOTENTIEL'
        NITMPDS(2)=0
        CNST   ='SURFTEMPERATURE '
        CNDST  ='PROFTEMPERATURE '
        CNRDST ='INTSURFTEMPERATU'
        CNSSW  ='SURFRESERV.EAU  '
        CNDSW  ='PROFRESERV.EAU  '
        CNRDSW ='RELAPROP.RMAX.EA'
        CNCSSW ='SURFPROP.RMAX.EA'
        CNCDSW ='PROFPROP.RMAX.EA'
        CNSD   ='SNOWDEPTH       '
        CNSR   ='SURFACEROUGHN.G '
        CNBSR  ='BARE.SURF.ROUG.G'
        CNAL   ='SURFALBEDO      '
        CNEMIS ='SURFEMISSIVITE  '
        CNSDOG ='STD.DEV.OROGRAPH'
        NITMPDS(16)=0
        CNVEG  ='PERCENTAGE_VEG  '
        CNLAN  ='PERCENTAGE_LAND '
        CNACOT ='SURFVAR.GEOP.ANI'
        CNDPAT ='SURFVAR.GEOP.DIR'
        CNIVEG ='SURFIND.VEG.DOMI'
        CNRSMIN='SURFRESI.STO.MIN'
        CNARG  ='SURFPROP.ARGILE '
        CNSAB  ='SURFPROP.SABLE  '
        CND2   ='SURFEPAIS.SOL   '
        CNLAI  ='SURFIND.FOLIAIRE'
        CNHV   ='SURFRES.EVAPOTRA'
        CNZ0H  ='SURFGZ0.THERM   '
        CNIC   ='SURFRESERV.INTER'
        CNALSN ='SURFALBEDO NEIGE'
        CNSNDE ='SURFDENSIT.NEIGE'
        CNBAAL ='SURFALBEDO.COMPL'
        CNSTL1 ='LEV1TEMPERATURE '
        CNSWL1 ='LEV1RESERV.EAU  '
        CNSTL2 ='LEV2TEMPERATURE '
        CNSWL2 ='LEV2RESERV.EAU  '
        CNSTL3 ='LEV3TEMPERATURE '
        CNSWL3 ='LEV3RESERV.EAU  '
        CNSTL4 ='LEV4TEMPERATURE '
        CNSWL4 ='LEV4RESERV.EAU  '
        CNTSN  ='TEMP.SNOWLAYER  '
        CNISOR ='ANISO.SUB.SOROG '
        CNANOR ='ANGLE.SUB.SOROG '
        CNSLOR ='SLOPE.SUB.SOROG '
        CNLSRH ='LOG.SURF.ROUGH  '
        CNSKT  ='SKINTEMPERATURE '
        CNASQ  ='AP.SURF.HUMIDITY'
        CNSRC  ='SKINRESERV.EAU  '

        CNLSP  ='LARGESCAPRECIP. '
        CNCP   ='CONV.PRECIP.    '
        CNSF   ='SNOWFALL        '
        CNBLD  ='PBL.DISSIP.     '
        CNSSHF ='S.S.HEAT.FLUX.  '
        CNSLHF ='S.L.HEAT.FLUX.  '
        CNMSLD ='MSL             '
        CNTCC  ='TOTAL.CC        '
        CN10U  ='10M.UWIND       '
        CN10V  ='10M.VWIND       '
        CN2T   ='2M.TEMPERATURE  '
        CN2D   ='2M.DEWPOINT     '
        CNSSR  ='S.SOLAR.RAD.    '
        CNSTR  ='S.THERMAL.RAD.  '
        CNTSR  ='T.SOLAR.RAD.    '
        CNTTR  ='T.THERMAL.RAD.  '
        CNEWSS ='U-STRESS        '
        CNNSSS ='V-STRESS        '
        CNE    ='EVAPORATION     '
        CNCCC  ='CONV.CC         '
        CNLCC  ='LOW.CC          '
        CNMCC  ='MEDIUM.CC       '
        CNHCC  ='HIGH.CC         '
        CNLGWS ='LAT.GRAV.WAVE.ST'
        CNMGWS ='MER.GRAV.WAVE.ST'
        CNGWD  ='GRAV.WAVE.DISSIP'
        CNMX2T ='MAX.TEMP.       '
        CNMN2T ='MIN.TEMP.       '
        CNRO   ='RUNOFF          '
        CNALB  ='ALBEDO          '
        CNIEWSS='INST.X-SURF.ST. '
        CNINSSS='INST.Y-SURF.ST. '
        CNISSHF='INST.S.HEAT.FLUX'
        CNIE   ='INST.S.MOI.FLUX '
        CNCSF  ='CONV.SNOWFALL   '
        CNLSF  ='LARGE.SCALE.SNOW'
        CNZ0F  ='SURF.ROUGHNESS  '
        CNLZ0H ='LOG.S.ROUGH.HEAT'
        CNTCW  ='TOT.COL.WATER   '
        CNTCWV ='TOT.COL.WATVAPOU'
        CNSSRD ='S.SOLAR.RAD.DOWN'
        CNSTRD ='S.THERM.RAD.DOWN'
        CNTCO3 ='TOT.COL.OZON    '

        CNPSU1 ='SURF.01         '
        CNCHAR ='CHARNOCK.PARAM  '
        CNPSU3 ='SURF.03         '
        CNPSU4 ='SURF.04         '
        CNPSU5 ='SURF.05         '
        CNPSU6 ='SURF.06         '
        CNPSU7 ='SURF.07         '
        CNPSU8 ='SURF.08         '  
        CNPSU9 ='SURF.09         '
        CNPSU10='SURF.10         '
        CNPSU11='SURF.11         '
        CNPSU12='SURF.12         '
        CNPSU13='SURF.13         '
        CNPSU14='SURF.14         '
        CNPSU15='SURF.15         '
        CNPSU16='SURF.16         '
        CNPSU17='SURF.17         '
        CNPSU18='SURF.18         '  
        CNPSU19='SURF.19         '
        CNPSU20='SURF.20         '
        CNPSU21='SURF.21         '
        CNPSU22='SURF.22         '
        CNPSU23='SURF.23         '
        CNPSU24='SURF.24         '
        CNPSU25='SURF.25         '
        CNPSU26='SURF.26         '
        CNPSU27='SURF.27         '
        CNPSU28='SURF.28         '  
        CNPSU29='SURF.29         '
        CNPSU30='SURF.30         '

        MNAMPDS( 1)=NGRBLSM  
        MNAMPDS( 2)=NGRBZ  
        MNAMPDS( 3)=NGRBSTL1 
        MNAMPDS( 4)=NGRB219 
        MNAMPDS( 5)=NGRB218  
        MNAMPDS( 6)=NGRBSWL1 
        MNAMPDS( 7)=NGRB217  
        MNAMPDS( 8)=NGRB216  
        MNAMPDS( 9)=NGRB215  
        MNAMPDS(10)=NGRB214  
        MNAMPDS(11)=NGRBSD   
        MNAMPDS(12)=NGRBSR   
        MNAMPDS(13)=NGRB213  
        MNAMPDS(14)=NGRBAL   
        MNAMPDS(15)=NGRB212  
        MNAMPDS(16)=NGRBSDOR 
        MNAMPDS(17)=NGRBVEG  
        MNAMPDS(18)=NGRB211 
        MNAMPDS(19)=NGRB210  
        MNAMPDS(20)=NGRB209  
!       MNAMPDS(21) to MNAMPDS(32) = ??? (ISBA surface fields).
        MNAMPDS(33)=NGRBSTL1
        MNAMPDS(34)=NGRBSWL1 
        MNAMPDS(35)=NGRBSTL2 
        MNAMPDS(36)=NGRBSWL2       
        MNAMPDS(37)=NGRBSTL3 
        MNAMPDS(38)=NGRBSWL3 
        MNAMPDS(39)=NGRBSTL4
        MNAMPDS(40)=NGRBSWL4 
        MNAMPDS(41)=NGRBTSN 
        MNAMPDS(42)=NGRBISOR 
        MNAMPDS(43)=NGRBANOR 
        MNAMPDS(44)=NGRBSLOR 
        MNAMPDS(45)=NGRBLSRH
        MNAMPDS(46)=NGRBSKT
        MNAMPDS(47)=NGRBASQ
        MNAMPDS(48)=NGRBSRC
!        diagnostics fields
        MNAMPDS(49)  = NGRBLSP
        MNAMPDS(50)  = NGRBCP
        MNAMPDS(51)  = NGRBSF
        MNAMPDS(52)  = NGRBBLD
        MNAMPDS(53)  = NGRBSSHF
        MNAMPDS(54)  = NGRBSLHF
        MNAMPDS(55)  = NGRBMSL
        MNAMPDS(56)  = NGRBTCC
        MNAMPDS(57)  = NGRB10U
        MNAMPDS(58)  = NGRB10V
        MNAMPDS(59)  = NGRB2T
        MNAMPDS(60)  = NGRB2D
        MNAMPDS(61)  = NGRBSSR
        MNAMPDS(62)  = NGRBSTR
        MNAMPDS(63)  = NGRBTSR
        MNAMPDS(64)  = NGRBTTR
        MNAMPDS(65)  = NGRBEWSS
        MNAMPDS(66)  = NGRBNSSS
        MNAMPDS(67)  = NGRBE
        MNAMPDS(68)  = NGRBCCC
        MNAMPDS(69)  = NGRBLCC
        MNAMPDS(70)  = NGRBMCC
        MNAMPDS(71)  = NGRBHCC
        MNAMPDS(72)  = NGRBLGWS
        MNAMPDS(73)  = NGRBMGWS
        MNAMPDS(74)  = NGRBGWD
        MNAMPDS(75)  = NGRBMX2T
        MNAMPDS(76)  = NGRBMN2T
        MNAMPDS(77)  = NGRBRO
        MNAMPDS(78)  = NGRBFAL
        MNAMPDS(79)  = NGRBIEWS
        MNAMPDS(80)  = NGRBINSS
        MNAMPDS(81)  = NGRBISHF
        MNAMPDS(82)  = NGRBIE
        MNAMPDS(83)  = NGRBCSF
        MNAMPDS(84)  = NGRBLSF
        MNAMPDS(85)  = NGRBFSR
        MNAMPDS(86)  = NGRBFLSR
        MNAMPDS(87)  = NGRBTCW
        MNAMPDS(88)  = NGRBTCWV
        MNAMPDS(89)  = NGRBSSRD
        MNAMPDS(90)  = NGRBSTRD
        MNAMPDS(91)  = NGRBTCO3
!        extra fields
        MNAMPDS(92)=NGRB189
        MNAMPDS(93)=NGRBCHAR
        MNAMPDS(94)=NGRB149 
        MNAMPDS(95)=NGRB150  
        MNAMPDS(96)=NGRB153
        MNAMPDS(97)=NGRB154 
        MNAMPDS(98)=NGRB159 
        MNAMPDS(99)=119
        MNAMPDS(100)=118
        MNAMPDS(101)=117
        MNAMPDS(102)=116
        MNAMPDS(103)=NGRB194
        MNAMPDS(104)=NGRB241
        MNAMPDS(105)=NGRB242
        MNAMPDS(106)=NGRB249
!        not in use yet negative grib codes
        IGRB=116
        MNAMPDS(107)=IGRB-1
        MNAMPDS(108)=IGRB-2
        MNAMPDS(109)=IGRB-3
        MNAMPDS(110)=IGRB-4
        MNAMPDS(111)=IGRB-5
        MNAMPDS(112)=IGRB-6  
        MNAMPDS(113)=IGRB-7
        MNAMPDS(114)=IGRB-8
        MNAMPDS(115)=IGRB-9
        MNAMPDS(116)=IGRB-10
        MNAMPDS(117)=IGRB-11
        MNAMPDS(118)=IGRB-12
        MNAMPDS(119)=IGRB-13
        MNAMPDS(120)=IGRB-14
        MNAMPDS(121)=IGRB-15

        NBLSM  =24
        NBGFIS =24
        NBST   =24
        NBDST  =24
        NBRDST =24
        NBSSW  =24
        NBDSW  =24
        NBRDSW =24
        NBCSSW =24
        NBCDSW =24
        NBSD   =24
        NBSR   =24
        NBBSR  =24
        NBAL   =24
        NBEMIS =24
        NBSDOG =24
        NBVEG  =24
        NBLAN  =24
        NBACOT =24
        NBDPAT =24
        NBIVEG =24
        NBRSMIN=24
        NBARG  =24
        NBSAB  =24
        NBD2   =24
        NBLAI  =24
        NBHV   =24
        NBZ0H  =24
        NBIC   =24
        NBALSN =24
        NBSNDE =24
        NBBAAL =24

        NILSM  =0
        NIGFIS =0
        NIST   =1
        NIDST  =1
        NIRDST =1
        NISSW  =1
        NIDSW  =1
        NIRDSW =1
        NICSSW =1
        NICDSW =1
        NISD   =1
        NISR   =1
        NIBSR  =1
        NIAL   =1
        NIEMIS =1
        NISDOG =0
        NIVEG  =1
        NILAN  =1
        NIACOT =1
        NIDPAT =1
        NIIVEG =1
        NIRSMIN=1
        NIARG  =1
        NISAB  =1
        NID2   =1
        NILAI  =1
        NIHV   =1
        NIZ0H  =1
        NIIC   =1
        NIALSN =1
        NISNDE =1
        NIBAAL =1

        NVLSM  =0
        NVGFIS =0
        NVST   =0
        NVDST  =0
        NVRDST =0
        NVSSW  =0
        NVDSW  =0
        NVRDSW =0
        NVCSSW =0
        NVCDSW =0
        NVSD   =0
        NVSR   =0
        NVBSR  =0
        NVAL   =0
        NVEMIS =0
        NVSDOG =0
        NVVEG  =0
        NVLAN  =0
        NVACOT =0
        NVDPAT =0
        NVIVEG =0
        NVRSMIN=0
        NVARG  =0
        NVSAB  =0
        NVD2   =0
        NVLAI  =0
        NVHV   =0
        NVZ0H  =0
        NVIC   =0
        NVALSN =0
        NVSNDE =0
        NVBAAL =0

      ELSE

        C1NAMP=" "
        DO JJ=1, JPOSPHY
          NVECPDS(JJ)=0
          NITMPDS(JJ)=1
          NBITPDS(JJ)=24
        ENDDO
        CNLSM  ="SURFIND.TERREMER"
        NITMPDS(1)=0
        CNGFIS ="SURFGEOPOTENTIEL"
        NITMPDS(2)=0
        CNST   ="SURFTEMPERATURE "
        CNDST  ="PROFTEMPERATURE "
        CNRDST ="INTSURFTEMPERATU"
        CNSSW  ="SURFRESERV.EAU  "
        CNDSW  ="PROFRESERV.EAU  "
        CNFDSW ="PROFRESERV.GLACE"
        CNRDSW ="RELAPROP.RMAX.EA"
        CNCSSW ="SURFPROP.RMAX.EA"
        CNCDSW ="PROFPROP.RMAX.EA"
        CNSD   ="SURFRESERV.NEIGE"
        CNSR   ="SURFZ0.FOIS.G   "
        CNBSR  ="SURFZ0REL.FOIS.G"
        CNAL   ="SURFALBEDO      "
        CNEMIS ="SURFEMISSIVITE  "
        CNSDOG ="SURFET.GEOPOTENT"
        NITMPDS(16)=0
        CNVEG  ="SURFPROP.VEGETAT"
        CNLAN  ="SURFPROP.TERRE  "
        CNACOT ="SURFVAR.GEOP.ANI"
        CNDPAT ="SURFVAR.GEOP.DIR"
        CNIVEG ='SURFIND.VEG.DOMI'
        CNRSMIN='SURFRESI.STO.MIN'
        CNARG  ='SURFPROP.ARGILE '
        CNSAB  ='SURFPROP.SABLE  '
        CND2   ='SURFEPAIS.SOL   '
        CNLAI  ='SURFIND.FOLIAIRE'
        CNHV   ='SURFRES.EVAPOTRA'
        CNZ0H  ='SURFGZ0.THERM   '
        CNIC   ='SURFRESERV.INTER'
        CNALSN ='SURFALBEDO NEIGE'
        CNSNDE ='SURFDENSIT.NEIGE'
        CNBAAL ='SURFALBEDO.COMPL'

        NBLSM  =24
        NBGFIS =24
        NBST   =24
        NBDST  =24
        NBRDST =24
        NBSSW  =24
        NBDSW  =24
        NBFDSW =24
        NBRDSW =24
        NBCSSW =24
        NBCDSW =24
        NBSD   =24
        NBSR   =24
        NBBSR  =24
        NBAL   =24
        NBEMIS =24
        NBSDOG =24
        NBVEG  =24
        NBLAN  =24
        NBACOT =24
        NBDPAT =24
        NBIVEG =24
        NBRSMIN=24
        NBARG  =24
        NBSAB  =24
        NBD2   =24
        NBLAI  =24
        NBHV   =24
        NBZ0H  =24
        NBIC   =24
        NBALSN =24
        NBSNDE =24
        NBBAAL =24

        NILSM  =0
        NIGFIS =0
        NIST   =1
        NIDST  =1
        NIRDST =1
        NISSW  =1
        NIDSW  =1
        NIFDSW =1
        NIRDSW =1
        NICSSW =1
        NICDSW =1
        NISD   =1
        NISR   =1
        NIBSR  =1
        NIAL   =1
        NIEMIS =1
        NISDOG =0
        NIVEG  =1
        NILAN  =1
        NIACOT =1
        NIDPAT =1
        NIIVEG =1
        NIRSMIN=1
        NIARG  =1
        NISAB  =1
        NID2   =1
        NILAI  =1
        NIHV   =1
        NIZ0H  =1
        NIIC   =1
        NIALSN =1
        NISNDE =1
        NIBAAL =1

        NVLSM  =0
        NVGFIS =0
        NVST   =0
        NVDST  =0
        NVRDST =0
        NVSSW  =0
        NVDSW  =0
        NVFDSW =0
        NVRDSW =0
        NVCSSW =0
        NVCDSW =0
        NVSD   =0
        NVSR   =0
        NVBSR  =0
        NVAL   =0
        NVEMIS =0
        NVSDOG =0
        NVVEG  =0
        NVLAN  =0
        NVACOT =0
        NVDPAT =0
        NVIVEG =0
        NVRSMIN=0
        NVARG  =0
        NVSAB  =0
        NVD2   =0
        NVLAI  =0
        NVHV   =0
        NVZ0H  =0
        NVIC   =0
        NVALSN =0
        NVSNDE =0
        NVBAAL =0

      ENDIF

!     ------------------------------------------------------------------

!        4. Cumulated fluxes

      C1NAMC=" "
      DO JJ=1, JPOSCFU
        NVECCDS(JJ)=0
        NITMCDS(JJ)=0
        NBITCDS(JJ)=24
      ENDDO
      CNCLSP="SURFPREC.EAU.GECHELLE"
      CNCCP ="SURFPREC.EAU.CONVECTIVE"
      CNCLSS="SURFPREC.NEI.GECHELLE"
      CNCCSF="SURFPREC.NEI.CONVECTIVE"
      CNCUSS="SURFTENS.TURB.ZONAL "
      NVECCDS(5)=1
      NITMCDS(5)=1
      CNCVSS="SURFTENS.TURB.MERIDIEN"
      NVECCDS(6)=1
      NITMCDS(6)=1
      CNCSSH="SURFFLU.CHA.SENSIBLE"
      CNCSLH="SURFCHAL LATENTE "
      CNCTSP="SURFPRESSION SOL    "
      CNCTCC="ATMONEBUL.TOTALE     "
      CNCBLD="SURFDISSIP SURF     "
      CNCSSR="SURFFLU.RAY.SOLAIRE "
      CNCSTR="SURFFLU.RAY.THERMIQUE"
      CNCTSR="SOMMFLU.RAY.SOLAIRE "
      CNCTTR="SOMMFLU.RAY.THERMIQUE"
      CNCCCC="ATMONEBUL.CONVECTIVE"
      CNCHCC="ATMONEBUL.HAUTE     "
      CNCMCC="ATMONEBUL.MOYENNE   "
      CNCLCC="ATMONEBUL.BASSE     "
      CNCUGW="SURFTENS.DMOG.ZONAL   "
      NVECCDS(20)=1
      NITMCDS(20)=1
      CNCVGW="SURFTENS.DMOG.MERIDIEN"
      NVECCDS(21)=1
      NITMCDS(21)=1
      CNCE  ="SURFFLU.MEVAP.EAU   "
      CNCS  ="SURFFLU.MSUBL.NEIGE "
      CNCLHE="SURFFLU.LAT.MEVAP   "
      CNCLHS="SURFFLU.LAT.MSUB    "
      CNCC  ="SURFCUMUL NEBUL     "
      CNCWS ="SURFCONTENU EAU     "
      CNCSNS="SURFRESERV NEIGE    "
      CNCQTO="ATMOHUMI TOTALE     "
      CNCTO3="ATMOOZONE TOTALE    "
      CNCTME="TOPMESO ENTH       "
      CNCICE="ATMOHUMI SOLIDE     "
      CNCLI ="ATMOHUMI LIQUIDE    "
      CNCCVU="SURFFL.U  CONVEC    "
      CNCCVV="SURFFL.V  CONVEC    "
      CNCCVQ="SURFFL.Q  CONVEC    "
      CNCCVS="SURFFL.CT CONVEC    "
      CNCTUQ="SURFFL.Q  TURBUL   "
      CNCTUS="SURFFL.CT TURBUL    "
      CNCSOC="SURFRAYT SOL CL     "
      CNCTHC="SURFRAYT THER CL    "
      CNCSOP="SURFRAYT DIR SUR    "
      CNCTOP="TOPRAYT DIR SOM    "
      CNCSOD="SURFRAYT DIFF DE    "
      CNCTHD="SURFRAYT THER DE    "
      CNCFON="SURFFONTE NEIGE     "
      CNCCHS="SURFCHAL. DS SOL    "
      CNCEAS="SURFEAU DANS SOL    "
      CNCSRU="SURFRUISSELLEMENT   "
      CNCDRU="PROFRUISSELLEMENT   "
      CNCIRU="SURFRUISS. INTERCEPT"
      CNCETP="SURFEVAPOTRANSPIRATI"
      CNCTP ="SURFTRANSPIRATION   "

      NBCLSP=24
      NBCCP =24
      NBCLSS=24
      NBCCSF=24
      NBCUSS=24
      NBCVSS=24
      NBCSSH=24
      NBCSLH=24
      NBCTSP=24
      NBCTCC=24
      NBCBLD=24
      NBCSSR=24
      NBCSTR=24
      NBCTSR=24
      NBCTTR=24
      NBCCCC=24
      NBCHCC=24
      NBCMCC=24
      NBCLCC=24
      NBCUGW=24
      NBCVGW=24
      NBCE  =24
      NBCS  =24
      NBCLHE=24
      NBCLHS=24
      NBCC  =24
      NBCWS =24
      NBCSNS=24
      NBCQTO=24
      NBCTO3=24
      NBCTME=24
      NBCICE=24
      NBCLI =24
      NBCCVU=24
      NBCCVV=24
      NBCCVQ=24
      NBCCVS=24
      NBCTUQ=24
      NBCTUS=24
      NBCSOC=24
      NBCTHC=24
      NBCSOP=24
      NBCTOP=24
      NBCSOD=24
      NBCTHD=24
      NBCFON=24
      NBCCHS=24
      NBCEAS=24
      NBCSRU=24
      NBCDRU=24
      NBCIRU=24
      NBCETP=24
      NBCTP =24

      NICLSP=0
      NICCP =0
      NICLSS=0
      NICCSF=0
      NICUSS=1
      NICVSS=1
      NICSSH=0
      NICSLH=0
      NICTSP=0
      NICTCC=0
      NICBLD=0
      NICSSR=0
      NICSTR=0
      NICTSR=0
      NICTTR=0
      NICCCC=0
      NICHCC=0
      NICMCC=0
      NICLCC=0
      NICUGW=1
      NICVGW=1
      NICE  =0
      NICS  =0
      NICLHE=0
      NICLHS=0
      NICC  =0
      NICWS =0
      NICSNS=0
      NICQTO=0
      NICTO3=0
      NICTME=0
      NICICE=0
      NICLI =0
      NICCVU=0
      NICCVV=0
      NICCVQ=0
      NICCVS=0
      NICTUQ=0
      NICTUS=0
      NICSOC=0
      NICTHC=0
      NICSOP=0
      NICTOP=0
      NICSOD=0
      NICTHD=0
      NICFON=0
      NICCHS=0
      NICEAS=0
      NICSRU=0
      NICDRU=0
      NICIRU=0
      NICETP=0
      NICTP =0

      NVCLSP=0
      NVCCP =0
      NVCLSS=0
      NVCCSF=0
      NVCUSS=1
      NVCVSS=1
      NVCSSH=0
      NVCSLH=0
      NVCTSP=0
      NVCTCC=0
      NVCBLD=0
      NVCSSR=0
      NVCSTR=0
      NVCTSR=0
      NVCTTR=0
      NVCCCC=0
      NVCHCC=0
      NVCMCC=0
      NVCLCC=0
      NVCUGW=1
      NVCVGW=1
      NVCE  =0
      NVCS  =0
      NVCLHE=0
      NVCLHS=0
      NVCC  =0
      NVCWS =0
      NVCSNS=0
      NVCQTO=0
      NVCTO3=0
      NVCTME=0
      NVCICE=0
      NVCLI =0
      NVCCVU=0
      NVCCVV=0
      NVCCVQ=0
      NVCCVS=0
      NVCTUQ=0
      NVCTUS=0
      NVCSOC=0
      NVCTHC=0
      NVCSOP=0
      NVCTOP=0
      NVCSOD=0
      NVCTHD=0
      NVCFON=0
      NVCCHS=0
      NVCEAS=0
      NVCSRU=0
      NVCDRU=0
      NVCIRU=0
      NVCETP=0
      NVCTP =0

!     ------------------------------------------------------------------

!        5. Instantaneous fluxes

      C1NAMX=" "
      DO JJ=1, JPOSXFU
        NVECXDS(JJ)=0
        NITMXDS(JJ)=0
        NBITXDS(JJ)=24
      ENDDO
      CNXTCC="SURFNEBUL.TOTALE    "
      CNX10U="CLSVENT.ZONAL      "
      NVECXDS(2)=1
      NITMXDS(2)=1
      CNX10V="CLSVENT.MERIDIEN   "
      NVECXDS(3)=1
      NITMXDS(3)=1
      CNX2T ="CLSTEMPERATURE     "
      NITMXDS(4)=1
      CNX2SH="CLSHUMI.SPECIFIQUE "
      NITMXDS(5)=1
      CNX2RH="CLSHUMI.RELATIVE   "
      NITMXDS(6)=1
      CNXCCC="SURFNEBUL.CONVECTIVE"
      CNXHCC="SURFNEBUL.HAUTE     "
      CNXMCC="SURFNEBUL.MOYENNE   "
      CNXLCC="SURFNEBUL.BASSE     "
      CNXX2T="CLSMINI.TEMPERATURE"
      NITMXDS(11)=1
      CNXN2T="CLSMAXI.TEMPERATURE"
      NITMXDS(12)=1
      CNXC  ="SURFCUMUL NEBUL     "
      CNXCVU="S000FL.U  CONVEC    "
      CNXCVV="S000FL.V  CONVEC    "
      CNXCVQ="S000FL.Q  CONVEC    "
      CNXCVS="S000FL.CT CONVEC    "
      CNXTUU="S000FL.U  TURBUL    "
      CNXTUV="S000FL.V  TURBUL    "
      CNXTUQ="S000FL.Q  TURBUL    "
      CNXTUS="S000FL.CT TURBUL    "
      CNXGDU="S000FL.U ONDG.OR    "
      CNXGDV="S000FL.V ONDG.OR    "
      CNXLSP="S000PLUIE STRATI    "
      CNXCP ="S000PLUIE CONVEC    "
      CNXLSS="S000NEIGE STRATI    "
      CNXCSF="S000NEIGE CONVEC    "
      CNXSSR="S000RAYT.SOLAIRE    "
      CNXSTR="S000RAYT.TERREST    "
      CNXTSR="SOMMRAYT.SOLAIRE    "
      CNXTTR="SOMMRAYT.TERREST    "
      CNXUBL="SURFU NIVBAS        "
      CNXVBL="SURFV NIVBAS        "
      CNXTBL="SURFT NIVBAS        "
      CNXQBL="SURFQ NIVBAS        "
      CNXGBL="SURFGEOP NIVBAS     "
      CNXST ="SURFTEMPE SURF      "
      CNXDT ="SURFTEMPE PROF      "
      CNXSW ="SURFRESER SURF      "
      CNXDW ="SURFRESER PROF      "
      CNXSNS="SURFNEIGE           "

      NBXTCC=24
      NBX10U=24
      NBX10V=24
      NBX2T =24
      NBX2SH=24
      NBX2RH=24
      NBXCCC=24
      NBXHCC=24
      NBXMCC=24
      NBXLCC=24
      NBXX2T=24
      NBXN2T=24
      NBXC  =24
      NBXCVU=24
      NBXCVV=24
      NBXCVQ=24
      NBXCVS=24
      NBXTUU=24
      NBXTUV=24
      NBXTUQ=24
      NBXTUS=24
      NBXGDU=24
      NBXGDV=24
      NBXLSP=24
      NBXCP =24
      NBXLSS=24
      NBXCSF=24
      NBXSSR=24
      NBXSTR=24
      NBXTSR=24
      NBXTTR=24
      NBXUBL=24
      NBXVBL=24
      NBXTBL=24
      NBXQBL=24
      NBXGBL=24
      NBXST =24
      NBXDT =24
      NBXSW =24
      NBXDW =24
      NBXSNS=24

      NIXTCC=0
      NIX10U=1
      NIX10V=1
      NIX2T =1
      NIX2SH=1
      NIX2RH=1
      NIXCCC=0
      NIXHCC=0
      NIXMCC=0
      NIXLCC=0
      NIXX2T=1
      NIXN2T=1
      NIXC  =0
      NIXCVU=0
      NIXCVV=0
      NIXCVQ=0
      NIXCVS=0
      NIXTUU=0
      NIXTUV=0
      NIXTUQ=0
      NIXTUS=0
      NIXGDU=0
      NIXGDV=0
      NIXLSP=0
      NIXCP =0
      NIXLSS=0
      NIXCSF=0
      NIXSSR=0
      NIXSTR=0
      NIXTSR=0
      NIXTTR=0
      NIXUBL=0
      NIXVBL=0
      NIXTBL=0
      NIXQBL=0
      NIXGBL=0
      NIXST =0
      NIXDT =0
      NIXSW =0
      NIXDW =0
      NIXSNS=0

      NVXTCC=0
      NVX10U=1
      NVX10V=1
      NVX2T =0
      NVX2SH=0
      NVX2RH=0
      NVXCCC=0
      NVXHCC=0
      NVXMCC=0
      NVXLCC=0
      NVXX2T=0
      NVXN2T=0
      NVXC  =0
      NVXCVU=0
      NVXCVV=0
      NVXCVQ=0
      NVXCVS=0
      NVXTUU=0
      NVXTUV=0
      NVXTUQ=0
      NVXTUS=0
      NVXGDU=0
      NVXGDV=0
      NVXLSP=0
      NVXCP =0
      NVXLSS=0
      NVXCSF=0
      NVXSSR=0
      NVXSTR=0
      NVXTSR=0
      NVXTTR=0
      NVXUBL=0
      NVXVBL=0
      NVXTBL=0
      NVXQBL=0
      NVXGBL=0
      NVXST =0
      NVXDT =0
      NVXSW =0
      NVXDW =0
      NVXSNS=0

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUAFN1

