      SUBROUTINE SUAFN1


      USE PARFPOS  , ONLY : JPOSSCVA
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMAFN 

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
!        Modified by K. YESSAD and R. EL KHATIS (97-10-21):
!         - add NH and ISBA fields already introduced in AL07.
!        Modified by D. Giard (97-12-16) - frozen soil water
!        R. El Khatib : 98-04-06 simplifications
!        R. El Khatib : 98-04-06 Do not pack orography by default
!        C. Fischer : 98-09-10 change name of passive scalars
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)


!     ------------------------------------------------------------------


      IF (LECMWF) THEN

!        1. Dynamics DYN3D (upper fields):

        CNZ   ='GEOPOTENTIAL'  ; NBZ   =24 ; NSZ   =24
        CNT   ='TEMPERATURE '  ; NBT   =24 ; NST   =24
        CNU   ='U-VELOCITY  '  ; NBU   =24 ; NSU   =24
        CNV   ='V-VELOCITY  '  ; NBV   =24 ; NSV   =24
        CNQ   ='SPECIFIC.HUM'  ; NBQ   =24 ; NSQ   =24
        CNR   ='RELATIVE_HUM'  ; NBR   =24 ; NSR   =24
        CNS   ='CLOUDICECONT'  ; NBS   =24 ; NSS   =24
        CNVV  ='VERTVELOCITY'  ; NBVV  =24 ; NSVV  =24
        CNVOR ='VORTICITY   '  ; NBVOR =24 ; NSVOR =24
        CNDIV ='DIVERGENCE  '  ; NBDIV =24 ; NSDIV =24
        CNTH  ='TEMPE_POTENT'  ; NBTH  =24 ; NSTH  =24
        CNPSI ='POT.VITESSE '  ; NBPSI =24 ; NSPSI =24
        CNKHI ='FONC.COURANT'  ; NBKHI =24 ; NSKHI =24
        CNW   ='CLOUDLIQ.WAT'  ; NBW   =24 ; NSW   =24
        CNTPW ='THETA_PRIM_W'  ; NBTPW =24 ; NSTPW =24
        CNCLF ='CLOUD_COVER '  ; NBCLF =24 ; NSCLF =24
        CNWND ='WIND_VELOCIT'  ; NBWND =24 ; NSWND =24
        CNETH ='THETA_EQUIVA'  ; NBETH =24 ; NSETH =24
        CNABS ='ABS_VORTICIT'  ; NBABS =24 ; NSABS =24
        CNSTD ='STRET_DEFORM'  ; NBSTD =24 ; NSSTD =24
        CNSHD ='SHEAR_DEFORM'  ; NBSHD =24 ; NSSHD =24
        CNPV  ='POT_VORTICIT'  ; NBPV  =24 ; NSPV  =24
        CNWPV ='WET_VORTICIT'  ; NBWPV =24 ; NSWPV =24
        CNP   ='PRESSURE    '  ; NBP   =24 ; NSP   =24
        CNPD  ='????????????'  ; NBPD  =24 ; NSPD  =24
        CNVD  ='????????????'  ; NBVD  =24 ; NSVD  =24
        CNVW  ='????????????'  ; NBVW  =24 ; NSVW  =24
        CNUA1 ='UPPER_AIR.01'  ; NBUA1 =24 ; NSUA1 =24
        CNUA2 ='UPPER_AIR.02'  ; NBUA2 =24 ; NSUA2 =24
        CNUA3 ='UPPER_AIR.03'  ; NBUA3 =24 ; NSUA3 =24
        CNUA4 ='UPPER_AIR.04'  ; NBUA4 =24 ; NSUA4 =24
        CNUA5 ='UPPER_AIR.05'  ; NBUA5 =24 ; NSUA5 =24
        CNUA6 ='UPPER_AIR.06'  ; NBUA6 =24 ; NSUA6 =24
        CNUA7 ='UPPER_AIR.07'  ; NBUA7 =24 ; NSUA7 =24
        CNUA8 ='UPPER_AIR.08'  ; NBUA8 =24 ; NSUA8 =24
        CNUA9 ='UPPER_AIR.09'  ; NBUA9 =24 ; NSUA9 =24
        CNUA10='UPPER_AIR.10'  ; NBUA10=24 ; NSUA10=24
        CNUA11='UPPER_AIR.11'  ; NBUA11=24 ; NSUA11=24
        CNUA12='UPPER_AIR.12'  ; NBUA12=24 ; NSUA12=24
        CNUA13='UPPER_AIR.13'  ; NBUA13=24 ; NSUA13=24
        CNUA14='UPPER_AIR.14'  ; NBUA14=24 ; NSUA14=24
        CNUA15='UPPER_AIR.15'  ; NBUA15=24 ; NSUA15=24
        CNUA16='UPPER_AIR.16'  ; NBUA16=24 ; NSUA16=24
        DO JVAR=1,JPOSSCVA
          WRITE(CNSCVA(JVAR),'(''#'',I3.3,''.SCALAR '')') JVAR
          NBSCVA(JVAR)=24
          NSSCVA(JVAR)=24
        ENDDO

!        2. Dynamics DYN2D (surface fields):

        CNSP  ='SURFACEPRESSURE '  ; NBSP  =24  ; NSSP  =24
        CNMSL ='MSLPRESSURE     '  ; NBMSL =24  ; NSMSL =24
        CNFIS ='SPECSURFGEOPOTEN'  ; NBFIS =64  ; NSFIS =64
        CNGM  ='MAP_FACTOR      '  ; NBGM  =24  ; NSGM  =24
        CNFOL ='TROPO_FOLD_INDIC'  ; NBFOL =24  ; NSFOL =24
        CNSU1 ='SURF2D.01       '  ; NBSU1 =24  ; NSSU1 =24
        CNSU2 ='SURF2D.02       '  ; NBSU2 =24  ; NSSU2 =24
        CNSU3 ='SURF2D.03       '  ; NBSU3 =24  ; NSSU3 =24
        CNSU4 ='SURF2D.04       '  ; NBSU4 =24  ; NSSU4 =24
        CNSU5 ='SURF2D.05       '  ; NBSU5 =24  ; NSSU5 =24
        CNWWS ='????????????????'  ; NBWWS =24  ; NSWWS =24
        CNLNSP='LOG.SURF.PRESS  '  ; NBLNSP=24  ; NSLNSP=24

!        3. Physics:

        CNLSM  ='SURFIND.TERREMER' ; NBLSM  =24
        CNGFIS ='SURFGEOPOTENTIEL' ; NBGFIS =64
        CNST   ='SURFTEMPERATURE ' ; NBST   =24
        CNDST  ='PROFTEMPERATURE ' ; NBDST  =24
        CNRDST ='INTSURFTEMPERATU' ; NBRDST =24
        CNSSW  ='SURFRESERV.EAU  ' ; NBSSW  =24
        CNDSW  ='PROFRESERV.EAU  ' ; NBDSW  =24
        CNFDSW ='????????????????' ; NBFDSW =24
        CNRDSW ='RELAPROP.RMAX.EA' ; NBRDSW =24
        CNCSSW ='SURFPROP.RMAX.EA' ; NBCSSW =24
        CNCDSW ='PROFPROP.RMAX.EA' ; NBCDSW =24
        CNSD   ='SNOWDEPTH       ' ; NBSD   =24
        CNSR   ='SURFACEROUGHN.G ' ; NBSR   =24
        CNBSR  ='BARE.SURF.ROUG.G' ; NBBSR  =24
        CNAL   ='SURFALBEDO      ' ; NBAL   =24
        CNEMIS ='SURFEMISSIVITE  ' ; NBEMIS =24
        CNSDOG ='STD.DEV.OROGRAPH' ; NBSDOG =24
        CNVEG  ='PERCENTAGE_VEG  ' ; NBVEG  =24
        CNLAN  ='PERCENTAGE_LAND ' ; NBLAN  =24
        CNACOT ='SURFVAR.GEOP.ANI' ; NBACOT =24
        CNDPAT ='SURFVAR.GEOP.DIR' ; NBDPAT =24
        CNIVEG ='????????????????' ; NBIVEG =24
        CNRSMIN='????????????????' ; NBRSMIN=24
        CNARG  ='????????????????' ; NBARG  =24
        CNSAB  ='????????????????' ; NBSAB  =24
        CND2   ='????????????????' ; NBD2   =24
        CNLAI  ='????????????????' ; NBLAI  =24
        CNHV   ='????????????????' ; NBHV   =24
        CNZ0H  ='????????????????' ; NBZ0H  =24
        CNIC   ='????????????????' ; NBIC   =24
        CNALSN ='????????????????' ; NBALSN =24
        CNSNDE ='????????????????' ; NBSNDE =24
        CNBAAL ='????????????????' ; NBBAAL =24
        CNSTL1 ='LEV1TEMPERATURE ' ; NBSTL1 =24
        CNSWL1 ='LEV1RESERV.EAU  ' ; NBSWL1 =24
        CNSTL2 ='LEV2TEMPERATURE ' ; NBSTL2 =24
        CNSWL2 ='LEV2RESERV.EAU  ' ; NBSWL2 =24
        CNSTL3 ='LEV3TEMPERATURE ' ; NBSTL3 =24
        CNSWL3 ='LEV3RESERV.EAU  ' ; NBSWL3 =24
        CNSTL4 ='LEV4TEMPERATURE ' ; NBSTL4 =24
        CNSWL4 ='LEV4RESERV.EAU  ' ; NBSWL4 =24
        CNTSN  ='TEMP.SNOWLAYER  ' ; NBTSN  =24
        CNISOR ='ANISO.SUB.SOROG ' ; NBISOR =24
        CNANOR ='ANGLE.SUB.SOROG ' ; NBANOR =24
        CNSLOR ='SLOPE.SUB.SOROG ' ; NBSLOR =24
        CNLSRH ='LOG.SURF.ROUGH  ' ; NBLSRH =24
        CNSKT  ='SKINTEMPERATURE ' ; NBSKT  =24
        CNASQ  ='AP.SURF.HUMIDITY' ; NBASQ  =24
        CNSRC  ='SKINRESERV.EAU  ' ; NBSRC  =24
        CNLSP  ='LARGESCAPRECIP. ' ; NBLSP  =24
        CNCP   ='CONV.PRECIP.    ' ; NBCP   =24
        CNSF   ='SNOWFALL        ' ; NBSF   =24
        CNBLD  ='PBL.DISSIP.     ' ; NBBLD  =24
        CNSSHF ='S.S.HEAT.FLUX.  ' ; NBSSHF =24
        CNSLHF ='S.L.HEAT.FLUX.  ' ; NBSLHF =24
        CNMSLD ='MSL             ' ; NBMSLD =24
        CNTCC  ='TOTAL.CC        ' ; NBTCC  =24
        CN10U  ='10M.UWIND       ' ; NB10U  =24
        CN10V  ='10M.VWIND       ' ; NB10V  =24
        CN2T   ='2M.TEMPERATURE  ' ; NB2T   =24
        CN2D   ='2M.DEWPOINT     ' ; NB2D   =24
        CNSSR  ='S.SOLAR.RAD.    ' ; NBSSR  =24
        CNSTR  ='S.THERMAL.RAD.  ' ; NBSTR  =24
        CNTSR  ='T.SOLAR.RAD.    ' ; NBTSR  =24
        CNTTR  ='T.THERMAL.RAD.  ' ; NBTTR  =24
        CNEWSS ='U-STRESS        ' ; NBEWSS =24
        CNNSSS ='V-STRESS        ' ; NBNSSS =24
        CNE    ='EVAPORATION     ' ; NBE    =24
        CNCCC  ='CONV.CC         ' ; NBCCC  =24
        CNLCC  ='LOW.CC          ' ; NBLCC  =24
        CNMCC  ='MEDIUM.CC       ' ; NBMCC  =24
        CNHCC  ='HIGH.CC         ' ; NBHCC  =24
        CNLGWS ='LAT.GRAV.WAVE.ST' ; NBLGWS =24
        CNMGWS ='MER.GRAV.WAVE.ST' ; NBMGWS =24
        CNGWD  ='GRAV.WAVE.DISSIP' ; NBGWD  =24
        CNMX2T ='MAX.TEMP.       ' ; NBMX2T =24
        CNMN2T ='MIN.TEMP.       ' ; NBMN2T =24
        CNRO   ='RUNOFF          ' ; NBRO   =24
        CNALB  ='ALBEDO          ' ; NBALB  =24
        CNIEWSS='INST.X-SURF.ST. ' ; NBIEWSS=24
        CNINSSS='INST.Y-SURF.ST. ' ; NBINSSS=24
        CNISSHF='INST.S.HEAT.FLUX' ; NBISSHF=24
        CNIE   ='INST.S.MOI.FLUX ' ; NBIE   =24
        CNCSF  ='CONV.SNOWFALL   ' ; NBCSF  =24
        CNLSF  ='LARGE.SCALE.SNOW' ; NBLSF  =24
        CNZ0F  ='SURF.ROUGHNESS  ' ; NBZ0F  =24
        CNLZ0H ='LOG.S.ROUGH.HEAT' ; NBLZ0H =24
        CNTCW  ='TOT.COL.WATER   ' ; NBTCW  =24
        CNTCWV ='TOT.COL.WATVAPOU' ; NBTCWV =24
        CNSSRD ='S.SOLAR.RAD.DOWN' ; NBSSRD =24
        CNSTRD ='S.THERM.RAD.DOWN' ; NBSTRD =24
        CNTCO3 ='TOT.COL.OZON    ' ; NBTCO3 =24
        CNPSU1 ='SURF.01         ' ; NBPSU1 =24
        CNCHAR ='CHARNOCK.PARAM  ' ; NBCHAR =24
        CNPSU3 ='SURF.03         ' ; NBPSU3 =24
        CNPSU4 ='SURF.04         ' ; NBPSU4 =24
        CNPSU5 ='SURF.05         ' ; NBPSU5 =24
        CNPSU6 ='SURF.06         ' ; NBPSU6 =24
        CNPSU7 ='SURF.07         ' ; NBPSU7 =24
        CNPSU8 ='SURF.08         ' ; NBPSU8 =24
        CNPSU9 ='SURF.09         ' ; NBPSU9 =24
        CNPSU10='SURF.10         ' ; NBPSU10=24
        CNPSU11='SURF.11         ' ; NBPSU11=24
        CNPSU12='SURF.12         ' ; NBPSU12=24
        CNPSU13='SURF.13         ' ; NBPSU13=24
        CNPSU14='SURF.14         ' ; NBPSU14=24
        CNPSU15='SURF.15         ' ; NBPSU15=24
        CNPSU16='SURF.16         ' ; NBPSU16=24
        CNPSU17='SURF.17         ' ; NBPSU17=24
        CNPSU18='SURF.18         ' ; NBPSU18=24
        CNPSU19='SURF.19         ' ; NBPSU19=24
        CNPSU20='SURF.20         ' ; NBPSU20=24
        CNPSU21='SURF.21         ' ; NBPSU21=24
        CNPSU22='SURF.22         ' ; NBPSU22=24
        CNPSU23='SURF.23         ' ; NBPSU23=24
        CNPSU24='SURF.24         ' ; NBPSU24=24
        CNPSU25='SURF.25         ' ; NBPSU25=24
        CNPSU26='SURF.26         ' ; NBPSU26=24
        CNPSU27='SURF.27         ' ; NBPSU27=24
        CNPSU28='SURF.28         ' ; NBPSU28=24
        CNPSU29='SURF.29         ' ; NBPSU29=24
        CNPSU30='SURF.30         ' ; NBPSU30=24

      ELSE

!        1. Dynamics DYN3D (upper fields):

        CNZ   ='GEOPOTENTIEL'  ; NBZ   =24 ; NSZ   =24
        CNT   ='TEMPERATURE '  ; NBT   =24 ; NST   =24
        CNU   ='VENT_ZONAL  '  ; NBU   =24 ; NSU   =24
        CNV   ='VENT_MERIDIE'  ; NBV   =24 ; NSV   =24
        CNQ   ='HUMI.SPECIFI'  ; NBQ   =24 ; NSQ   =24
        CNR   ='HUMI_RELATIV'  ; NBR   =24 ; NSR   =24
        CNS   ='SOLID_WATER '  ; NBS   =24 ; NSS   =24
        CNVV  ='VITESSE_VERT'  ; NBVV  =24 ; NSVV  =24
        CNVOR ='VORTICITY   '  ; NBVOR =24 ; NSVOR =24
        CNDIV ='DIVERGENCE  '  ; NBDIV =24 ; NSDIV =24
        CNTH  ='TEMPE_POTENT'  ; NBTH  =24 ; NSTH  =24
        CNPSI ='POT.VITESSE '  ; NBPSI =24 ; NSPSI =24
        CNKHI ='FONC.COURANT'  ; NBKHI =24 ; NSKHI =24
        CNW   ='LIQUID_WATER'  ; NBW   =24 ; NSW   =24
        CNTPW ='THETA_PRIM_W'  ; NBTPW =24 ; NSTPW =24
        CNCLF ='CLOUD_FRACTI'  ; NBCLF =24 ; NSCLF =24
        CNWND ='WIND_VELOCIT'  ; NBWND =24 ; NSWND =24
        CNETH ='THETA_EQUIVA'  ; NBETH =24 ; NSETH =24
        CNABS ='ABS_VORTICIT'  ; NBABS =24 ; NSABS =24
        CNSTD ='STRET_DEFORM'  ; NBSTD =24 ; NSSTD =24
        CNSHD ='SHEAR_DEFORM'  ; NBSHD =24 ; NSSHD =24
        CNPV  ='POT_VORTICIT'  ; NBPV  =24 ; NSPV  =24
        CNWPV ='WET_VORTICIT'  ; NBWPV =24 ; NSWPV =24
        CNP   ='PRESSURE    '  ; NBP   =24 ; NSP   =24
        CNPD  ='PRESS.DEPART'  ; NBPD  =24 ; NSPD  =24
        CNVD  ='VERTIC.DIVER'  ; NBVD  =24 ; NSVD  =24
        CNVW  ='VERT.VELOCIT'  ; NBVW  =24 ; NSVW  =24
        CNUA1 ='UPPER_AIR.01'  ; NBUA1 =24 ; NSUA1 =24
        CNUA2 ='UPPER_AIR.02'  ; NBUA2 =24 ; NSUA2 =24
        CNUA3 ='UPPER_AIR.03'  ; NBUA3 =24 ; NSUA3 =24
        CNUA4 ='UPPER_AIR.04'  ; NBUA4 =24 ; NSUA4 =24
        CNUA5 ='UPPER_AIR.05'  ; NBUA5 =24 ; NSUA5 =24
        CNUA6 ='UPPER_AIR.06'  ; NBUA6 =24 ; NSUA6 =24
        CNUA7 ='UPPER_AIR.07'  ; NBUA7 =24 ; NSUA7 =24
        CNUA8 ='UPPER_AIR.08'  ; NBUA8 =24 ; NSUA8 =24
        CNUA9 ='UPPER_AIR.09'  ; NBUA9 =24 ; NSUA9 =24
        CNUA10='UPPER_AIR.10'  ; NBUA10=24 ; NSUA10=24
        CNUA11='UPPER_AIR.11'  ; NBUA11=24 ; NSUA11=24
        CNUA12='UPPER_AIR.12'  ; NBUA12=24 ; NSUA12=24
        CNUA13='UPPER_AIR.13'  ; NBUA13=24 ; NSUA13=24
        CNUA14='UPPER_AIR.14'  ; NBUA14=24 ; NSUA14=24
        CNUA15='UPPER_AIR.15'  ; NBUA15=24 ; NSUA15=24
        CNUA16='UPPER_AIR.16'  ; NBUA16=24 ; NSUA16=24
        DO JVAR=1,JPOSSCVA
          WRITE(CNSCVA(JVAR),'(''#'',I3.3,''.SCALAR '')') JVAR
          NBSCVA(JVAR)=24
          NSSCVA(JVAR)=24
        ENDDO

!        2. Dynamics DYN2D (surface fields):

        CNSP  ='SURFPRESSION    '  ; NBSP  =24  ; NSSP  =24
        CNMSL ='MSLPRESSURE     '  ; NBMSL =24  ; NSMSL =24
        CNFIS ='SPECSURFGEOPOTEN'  ; NBFIS =64  ; NSFIS =64
        CNGM  ='MAP_FACTOR      '  ; NBGM  =24  ; NSGM  =24
        CNFOL ='TROPO_FOLD_INDIC'  ; NBFOL =24  ; NSFOL =24
        CNSU1 ='JETVENT_ZONAL   '  ; NBSU1 =24  ; NSSU1 =24
        CNSU2 ='JETVENT_MERIDIEN'  ; NBSU2 =24  ; NSSU2 =24
        CNSU3 ='JETPRESSURE     '  ; NBSU3 =24  ; NSSU3 =24
        CNSU4 ='ICAOTROP.PRESSUR'  ; NBSU4 =24  ; NSSU4 =24
        CNSU5 ='ICAOTROP.TEMPERA'  ; NBSU5 =24  ; NSSU5 =24
        CNWWS ='SURFVERT.VELOCIT'  ; NBWWS =24  ; NSWWS =24
        CNLNSP='????????????????'  ; NBLNSP=24  ; NSLNSP=24

!        3. Physics:

        CNLSM  ='SURFIND.TERREMER' ; NBLSM  =24
        CNGFIS ='SURFGEOPOTENTIEL' ; NBGFIS =64
        CNST   ='SURFTEMPERATURE ' ; NBST   =24
        CNDST  ='PROFTEMPERATURE ' ; NBDST  =24
        CNRDST ='INTSURFTEMPERATU' ; NBRDST =24
        CNSSW  ='SURFRESERV.EAU  ' ; NBSSW  =24
        CNDSW  ='PROFRESERV.EAU  ' ; NBDSW  =24
        CNFDSW ='PROFRESERV.GLACE' ; NBFDSW =24
        CNRDSW ='RELAPROP.RMAX.EA' ; NBRDSW =24
        CNCSSW ='SURFPROP.RMAX.EA' ; NBCSSW =24
        CNCDSW ='PROFPROP.RMAX.EA' ; NBCDSW =24
        CNSD   ='SURFRESERV.NEIGE' ; NBSD   =24
        CNSR   ='SURFZ0.FOIS.G   ' ; NBSR   =24
        CNBSR  ='SURFZ0REL.FOIS.G' ; NBBSR  =24
        CNAL   ='SURFALBEDO      ' ; NBAL   =24
        CNEMIS ='SURFEMISSIVITE  ' ; NBEMIS =24
        CNSDOG ='SURFET.GEOPOTENT' ; NBSDOG =24
        CNVEG  ='SURFPROP.VEGETAT' ; NBVEG  =24
        CNLAN  ='SURFPROP.TERRE  ' ; NBLAN  =24
        CNACOT ='SURFVAR.GEOP.ANI' ; NBACOT =24
        CNDPAT ='SURFVAR.GEOP.DIR' ; NBDPAT =24
        CNIVEG ='SURFIND.VEG.DOMI' ; NBIVEG =24
        CNRSMIN='SURFRESI.STO.MIN' ; NBRSMIN=24
        CNARG  ='SURFPROP.ARGILE ' ; NBARG  =24
        CNSAB  ='SURFPROP.SABLE  ' ; NBSAB  =24
        CND2   ='SURFEPAIS.SOL   ' ; NBD2   =24
        CNLAI  ='SURFIND.FOLIAIRE' ; NBLAI  =24
        CNHV   ='SURFRES.EVAPOTRA' ; NBHV   =24
        CNZ0H  ='SURFGZ0.THERM   ' ; NBZ0H  =24
        CNIC   ='SURFRESERV.INTER' ; NBIC   =24
        CNALSN ='SURFALBEDO NEIGE' ; NBALSN =24
        CNSNDE ='SURFDENSIT.NEIGE' ; NBSNDE =24
        CNBAAL ='SURFALBEDO.COMPL' ; NBBAAL =24
        CNSTL1 ='????????????????' ; NBSTL1 =24
        CNSWL1 ='????????????????' ; NBSWL1 =24
        CNSTL2 ='????????????????' ; NBSTL2 =24
        CNSWL2 ='????????????????' ; NBSWL2 =24
        CNSTL3 ='????????????????' ; NBSTL3 =24
        CNSWL3 ='????????????????' ; NBSWL3 =24
        CNSTL4 ='????????????????' ; NBSTL4 =24
        CNSWL4 ='????????????????' ; NBSWL4 =24
        CNTSN  ='????????????????' ; NBTSN  =24
        CNISOR ='????????????????' ; NBISOR =24
        CNANOR ='????????????????' ; NBANOR =24
        CNSLOR ='????????????????' ; NBSLOR =24
        CNLSRH ='????????????????' ; NBLSRH =24
        CNSKT  ='????????????????' ; NBSKT  =24
        CNASQ  ='????????????????' ; NBASQ  =24
        CNSRC  ='????????????????' ; NBSRC  =24
        CNLSP  ='????????????????' ; NBLSP  =24
        CNCP   ='????????????????' ; NBCP   =24
        CNSF   ='????????????????' ; NBSF   =24
        CNBLD  ='????????????????' ; NBBLD  =24
        CNSSHF ='????????????????' ; NBSSHF =24
        CNSLHF ='????????????????' ; NBSLHF =24
        CNMSLD ='????????????????' ; NBMSLD =24
        CNTCC  ='????????????????' ; NBTCC  =24
        CN10U  ='????????????????' ; NB10U  =24
        CN10V  ='????????????????' ; NB10V  =24
        CN2T   ='????????????????' ; NB2T   =24
        CN2D   ='????????????????' ; NB2D   =24
        CNSSR  ='????????????????' ; NBSSR  =24
        CNSTR  ='????????????????' ; NBSTR  =24
        CNTSR  ='????????????????' ; NBTSR  =24
        CNTTR  ='????????????????' ; NBTTR  =24
        CNEWSS ='????????????????' ; NBEWSS =24
        CNNSSS ='????????????????' ; NBNSSS =24
        CNE    ='????????????????' ; NBE    =24
        CNCCC  ='????????????????' ; NBCCC  =24
        CNLCC  ='????????????????' ; NBLCC  =24
        CNMCC  ='????????????????' ; NBMCC  =24
        CNHCC  ='????????????????' ; NBHCC  =24
        CNLGWS ='????????????????' ; NBLGWS =24
        CNMGWS ='????????????????' ; NBMGWS =24
        CNGWD  ='????????????????' ; NBGWD  =24
        CNMX2T ='????????????????' ; NBMX2T =24
        CNMN2T ='????????????????' ; NBMN2T =24
        CNRO   ='????????????????' ; NBRO   =24
        CNALB  ='????????????????' ; NBALB  =24
        CNIEWSS='????????????????' ; NBIEWSS=24
        CNINSSS='????????????????' ; NBINSSS=24
        CNISSHF='????????????????' ; NBISSHF=24
        CNIE   ='????????????????' ; NBIE   =24
        CNCSF  ='????????????????' ; NBCSF  =24
        CNLSF  ='????????????????' ; NBLSF  =24
        CNZ0F  ='????????????????' ; NBZ0F  =24
        CNLZ0H ='????????????????' ; NBLZ0H =24
        CNTCW  ='????????????????' ; NBTCW  =24
        CNTCWV ='????????????????' ; NBTCWV =24
        CNSSRD ='????????????????' ; NBSSRD =24
        CNSTRD ='????????????????' ; NBSTRD =24
        CNTCO3 ='????????????????' ; NBTCO3 =24
        CNPSU1 ='????????????????' ; NBPSU1 =24
        CNCHAR ='????????????????' ; NBCHAR =24
        CNPSU3 ='????????????????' ; NBPSU3 =24
        CNPSU4 ='????????????????' ; NBPSU4 =24
        CNPSU5 ='????????????????' ; NBPSU5 =24
        CNPSU6 ='????????????????' ; NBPSU6 =24
        CNPSU7 ='????????????????' ; NBPSU7 =24
        CNPSU8 ='????????????????' ; NBPSU8 =24
        CNPSU9 ='????????????????' ; NBPSU9 =24
        CNPSU10='????????????????' ; NBPSU10=24
        CNPSU11='????????????????' ; NBPSU11=24
        CNPSU12='????????????????' ; NBPSU12=24
        CNPSU13='????????????????' ; NBPSU13=24
        CNPSU14='????????????????' ; NBPSU14=24
        CNPSU15='????????????????' ; NBPSU15=24
        CNPSU16='????????????????' ; NBPSU16=24
        CNPSU17='????????????????' ; NBPSU17=24
        CNPSU18='????????????????' ; NBPSU18=24
        CNPSU19='????????????????' ; NBPSU19=24
        CNPSU20='????????????????' ; NBPSU20=24
        CNPSU21='????????????????' ; NBPSU21=24
        CNPSU22='????????????????' ; NBPSU22=24
        CNPSU23='????????????????' ; NBPSU23=24
        CNPSU24='????????????????' ; NBPSU24=24
        CNPSU25='????????????????' ; NBPSU25=24
        CNPSU26='????????????????' ; NBPSU26=24
        CNPSU27='????????????????' ; NBPSU27=24
        CNPSU28='????????????????' ; NBPSU28=24
        CNPSU29='????????????????' ; NBPSU29=24
        CNPSU30='????????????????' ; NBPSU30=24

      ENDIF

!     ------------------------------------------------------------------

!        4. Cumulated fluxes

      CNCLSP='SURFPREC.EAU.GEC'  ; NBCLSP=24
      CNCCP ='SURFPREC.EAU.CON'  ; NBCCP =24
      CNCLSS='SURFPREC.NEI.GEC'  ; NBCLSS=24
      CNCCSF='SURFPREC.NEI.CON'  ; NBCCSF=24
      CNCUSS='SURFTENS.TURB.ZO'  ; NBCUSS=24
      CNCVSS='SURFTENS.TURB.ME'  ; NBCVSS=24
      CNCSSH='SURFFLU.CHA.SENS'  ; NBCSSH=24
      CNCSLH='SURFCHAL LATENTE'  ; NBCSLH=24
      CNCTSP='SURFPRESSION SOL'  ; NBCTSP=24
      CNCTCC='ATMONEBUL.TOTALE'  ; NBCTCC=24
      CNCBLD='SURFDISSIP SURF '  ; NBCBLD=24
      CNCSSR='SURFFLU.RAY.SOLA'  ; NBCSSR=24
      CNCSTR='SURFFLU.RAY.THER'  ; NBCSTR=24
      CNCTSR='SOMMFLU.RAY.SOLA'  ; NBCTSR=24
      CNCTTR='SOMMFLU.RAY.THER'  ; NBCTTR=24
      CNCCCC='ATMONEBUL.CONVEC'  ; NBCCCC=24
      CNCHCC='ATMONEBUL.HAUTE '  ; NBCHCC=24
      CNCMCC='ATMONEBUL.MOYENN'  ; NBCMCC=24
      CNCLCC='ATMONEBUL.BASSE '  ; NBCLCC=24
      CNCUGW='SURFTENS.DMOG.ZO'  ; NBCUGW=24
      CNCVGW='SURFTENS.DMOG.ME'  ; NBCVGW=24
      CNCE  ='SURFFLU.MEVAP.EA'  ; NBCE  =24
      CNCS  ='SURFFLU.MSUBL.NE'  ; NBCS  =24
      CNCLHE='SURFFLU.LAT.MEVA'  ; NBCLHE=24
      CNCLHS='SURFFLU.LAT.MSUB'  ; NBCLHS=24
      CNCC  ='SURFCUMUL NEBUL '  ; NBCC  =24
      CNCWS ='SURFCONTENU EAU '  ; NBCWS =24
      CNCSNS='SURFRESERV NEIGE'  ; NBCSNS=24
      CNCQTO='ATMOHUMI TOTALE '  ; NBCQTO=24
      CNCTO3='ATMOOZONE TOTALE'  ; NBCTO3=24
      CNCTME='TOPMESO ENTH    '  ; NBCTME=24
      CNCICE='ATMOHUMI SOLIDE '  ; NBCICE=24
      CNCLI ='ATMOHUMI LIQUIDE'  ; NBCLI =24
      CNCCVU='SURFFL.U  CONVEC'  ; NBCCVU=24
      CNCCVV='SURFFL.V  CONVEC'  ; NBCCVV=24
      CNCCVQ='SURFFL.Q  CONVEC'  ; NBCCVQ=24
      CNCCVS='SURFFL.CT CONVEC'  ; NBCCVS=24
      CNCTUQ='SURFFL.Q  TURBUL'  ; NBCTUQ=24
      CNCTUS='SURFFL.CT TURBUL'  ; NBCTUS=24
      CNCSOC='SURFRAYT SOL CL '  ; NBCSOC=24
      CNCTHC='SURFRAYT THER CL'  ; NBCTHC=24
      CNCSOP='SURFRAYT DIR SUR'  ; NBCSOP=24
      CNCTOP='TOPRAYT DIR SOM '  ; NBCTOP=24
      CNCSOD='SURFRAYT DIFF DE'  ; NBCSOD=24
      CNCTHD='SURFRAYT THER DE'  ; NBCTHD=24
      CNCFON='SURFFONTE NEIGE '  ; NBCFON=24
      CNCCHS='SURFCHAL. DS SOL'  ; NBCCHS=24
      CNCEAS='SURFEAU DANS SOL'  ; NBCEAS=24
      CNCSRU='SURFRUISSELLEMEN'  ; NBCSRU=24
      CNCDRU='PROFRUISSELLEMEN'  ; NBCDRU=24
      CNCIRU='SURFRUISS. INTER'  ; NBCIRU=24
      CNCETP='SURFEVAPOTRANSPI'  ; NBCETP=24
      CNCTP ='SURFTRANSPIRATIO'  ; NBCTP =24

!     ------------------------------------------------------------------

!        5. Instantaneous fluxes

      CNXTCC='SURFNEBUL.TOTALE'  ; NBXTCC=24
      CNX10U='CLSVENT.ZONAL   '  ; NBX10U=24
      CNX10V='CLSVENT.MERIDIEN'  ; NBX10V=24
      CNX2T ='CLSTEMPERATURE  '  ; NBX2T =24
      CNX2SH='CLSHUMI.SPECIFIQ'  ; NBX2SH=24
      CNX2RH='CLSHUMI.RELATIVE'  ; NBX2RH=24
      CNXCCC='SURFNEBUL.CONVEC'  ; NBXCCC=24
      CNXHCC='SURFNEBUL.HAUTE '  ; NBXHCC=24
      CNXMCC='SURFNEBUL.MOYENN'  ; NBXMCC=24
      CNXLCC='SURFNEBUL.BASSE '  ; NBXLCC=24
      CNXN2T='CLSMINI.TEMPERAT'  ; NBXX2T=24
      CNXX2T='CLSMAXI.TEMPERAT'  ; NBXN2T=24
      CNXC  ='SURFCUMUL NEBUL '  ; NBXC  =24
      CNXCVU='S000FL.U  CONVEC'  ; NBXCVU=24
      CNXCVV='S000FL.V  CONVEC'  ; NBXCVV=24
      CNXCVQ='S000FL.Q  CONVEC'  ; NBXCVQ=24
      CNXCVS='S000FL.CT CONVEC'  ; NBXCVS=24
      CNXTUU='S000FL.U  TURBUL'  ; NBXTUU=24
      CNXTUV='S000FL.V  TURBUL'  ; NBXTUV=24
      CNXTUQ='S000FL.Q  TURBUL'  ; NBXTUQ=24
      CNXTUS='S000FL.CT TURBUL'  ; NBXTUS=24
      CNXGDU='S000FL.U ONDG.OR'  ; NBXGDU=24
      CNXGDV='S000FL.V ONDG.OR'  ; NBXGDV=24
      CNXLSP='S000PLUIE STRATI'  ; NBXLSP=24
      CNXCP ='S000PLUIE CONVEC'  ; NBXCP =24
      CNXLSS='S000NEIGE STRATI'  ; NBXLSS=24
      CNXCSF='S000NEIGE CONVEC'  ; NBXCSF=24
      CNXSSR='S000RAYT.SOLAIRE'  ; NBXSSR=24
      CNXSTR='S000RAYT.TERREST'  ; NBXSTR=24
      CNXTSR='SOMMRAYT.SOLAIRE'  ; NBXTSR=24
      CNXTTR='SOMMRAYT.TERREST'  ; NBXTTR=24
      CNXUBL='SURFU NIVBAS    '  ; NBXUBL=24
      CNXVBL='SURFV NIVBAS    '  ; NBXVBL=24
      CNXTBL='SURFT NIVBAS    '  ; NBXTBL=24
      CNXQBL='SURFQ NIVBAS    '  ; NBXQBL=24
      CNXGBL='SURFGEOP NIVBAS '  ; NBXGBL=24
      CNXST ='SURFTEMPE SURF  '  ; NBXST =24
      CNXDT ='SURFTEMPE PROF  '  ; NBXDT =24
      CNXSW ='SURFRESER SURF  '  ; NBXSW =24
      CNXDW ='SURFRESER PROF  '  ; NBXDW =24
      CNXSNS='SURFNEIGE       '  ; NBXSNS=24

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUAFN1

