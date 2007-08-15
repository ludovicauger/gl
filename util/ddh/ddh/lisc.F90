subroutine lisc(kdiml,cdlisc,klisc)
character*(*) cdlisc(kdiml)
cdlisc(001)= &
&'PITPFCTAGGS      FCTAGGS                   TEM' &
&//'PERATURE : COLLECTION OF RAIN DROPS (AGGS)    ' &
&//'           K/day          85.99506148113663   0'
cdlisc(002)= &
&'PITPFCTBERFI     FCTBERFI                  TEM' &
&//'PERATURE : BERGERON-FINDEISEN EFFECT (BERFI)  ' &
&//'           K/day          85.99506148113663   0'
cdlisc(003)= &
&'PITPFCTCFRZ      FCTCFRZ                   TEM' &
&//'PERATURE : CONTACT FREEZING (CFRZ)            ' &
&//'           K/day          85.99506148113663   0'
cdlisc(004)= &
&'PITPFCTDEPG      FCTDEPG                   TEM' &
&//'PERATURE : DEPOSITION ON GRAUPEL (DEPG)       ' &
&//'           K/day          85.99506148113663   0'
cdlisc(005)= &
&'PITPFCTDEPI      FCTDEPI                   TEM' &
&//'PERATURE : VW ADJUSTMENT (DEPI)               ' &
&//'           K/day          85.99506148113663   0'
cdlisc(006)= &
&'PITPFCTDEPS      FCTDEPS                   TEM' &
&//'PERATURE : DEPOSITION ON SNOW (DEPS)          ' &
&//'           K/day          85.99506148113663   0'
cdlisc(007)= &
&'PITPFCTDISSTUR   FCTDISSTUR                TEM' &
&//'PERATURE : TURBULENCE (DISSTUR)               ' &
&//'           K/day          85.99506148113663   0'
cdlisc(008)= &
&'PITPFCTDRYG      FCTDRYG                   TEM' &
&//'PERATURE : DRY GROWTH (DRYG)                  ' &
&//'           K/day          85.99506148113663   0'
cdlisc(009)= &
&'DITPFCTFLUVERTDYNFCTFLUVERTDYN             TEM' &
&//'PERATURE : FLUX VERTICAL DYNAMIQUE            ' &
&//'           K/day          85.99506148113663   0'
cdlisc(010)= &
&'PITPFCTHENUI     FCTHENUI                  TEM' &
&//'PERATURE : HETEROG. NUCLEATION (HENUI)        ' &
&//'           K/day          85.99506148113663   0'
cdlisc(011)= &
&'PITPFCTHON       FCTHON                    TEM' &
&//'PERATURE : HOMOG. NUCLEATION (HON)            ' &
&//'           K/day          85.99506148113663   0'
cdlisc(012)= &
&'PITPFCTMESO      FCTMESO                   TEM' &
&//'PERATURE : RAPPEL DANS LA MESOSPHERE          ' &
&//'           K/day          85.99506148113663   0'
cdlisc(013)= &
&'PITPFCTMLT       FCTMLT                    TEM' &
&//'PERATURE : MELTING OF GRAUPEL (MLT)           ' &
&//'           K/day          85.99506148113663   0'
cdlisc(014)= &
&'PITPFCTMLTI      FCTMLTI                   TEM' &
&//'PERATURE : MELTING OF CLOUD ICE (MLTI)        ' &
&//'           K/day          85.99506148113663   0'
cdlisc(015)= &
&'PITPFCTNEGC      FCTNEGC                   TEM' &
&//'PERATURE : NEGC                               ' &
&//'           K/day          85.99506148113663   0'
cdlisc(016)= &
&'PITPFCTNEGC1     FCTNEGC1                  TEM' &
&//'PERATURE : NEGC1                              ' &
&//'           K/day          85.99506148113663   0'
cdlisc(017)= &
&'PITPFCTPRECCSCOL FCTPRECCSCOL              TEM' &
&//'PERATURE : CH. SENS. DUE AUX PREC. CONV. LIQ. ' &
&//'           K/day          85.99506148113663   0'
cdlisc(018)= &
&'PITPFCTPRECCSCON FCTPRECCSCON              TEM' &
&//'PERATURE : CH. SENS. DUE AUX PREC. CONV. NEI. ' &
&//'           K/day          85.99506148113663   0'
cdlisc(019)= &
&'PITPFCTPRECCSSTL FCTPRECCSSTL              TEM' &
&//'PERATURE : CH. SENS. DUE AUX PREC. STRA. LIQ. ' &
&//'           K/day          85.99506148113663   0'
cdlisc(020)= &
&'PITPFCTPRECCSSTN FCTPRECCSSTN              TEM' &
&//'PERATURE : CH. SENS. DUE AUX PREC. STRA. NEI. ' &
&//'           K/day          85.99506148113663   0'
cdlisc(021)= &
&'PITPFCTPRECICOL  FCTPRECICOL               TEM' &
&//'PERATURE : PRECIP CONVECTIVES LIQUIDES        ' &
&//'           K/day          85.99506148113663   0'
cdlisc(022)= &
&'PITPFCTPRECICON  FCTPRECICON               TEM' &
&//'PERATURE : PRECIP CONVECTIVES NEIGEUSES       ' &
&//'           K/day          85.99506148113663   0'
cdlisc(023)= &
&'PITPFCTPRECISTL  FCTPRECISTL               TEM' &
&//'PERATURE : PRECIP STRATIFORMES LIQUIDES       ' &
&//'           K/day          85.99506148113663   0'
cdlisc(024)= &
&'PITPFCTPRECISTN  FCTPRECISTN               TEM' &
&//'PERATURE : PRECIP STRATIFORMES NEIGEUSES      ' &
&//'           K/day          85.99506148113663   0'
cdlisc(025)= &
&'PITPFCTRAYSOL1   FCTRAYSOL1                TEM' &
&//'PERATURE : RAYONNEMENT SOLAIRE                ' &
&//'           K/day          85.99506148113663   0'
cdlisc(026)= &
&'PITPFCTRAYTER1   FCTRAYTER1                TEM' &
&//'PERATURE : RAYONNEMENT THERMIQUE              ' &
&//'           K/day          85.99506148113663   0'
cdlisc(027)= &
&'PITPFCTREVA      FCTREVA                   TEM' &
&//'PERATURE : RAIN EVAPORATION (REVA)            ' &
&//'           K/day          85.99506148113663   0'
cdlisc(028)= &
&'PITPFCTRIM       FCTRIM                    TEM' &
&//'PERATURE : RIMING BY CLOUD DROPLETS (RIM)     ' &
&//'           K/day          85.99506148113663   0'
cdlisc(029)= &
&'PITPFCTSFR       FCTSFR                    TEM' &
&//'PERATURE : SPONTANEOUS FREEZING (SFR)         ' &
&//'           K/day          85.99506148113663   0'
cdlisc(030)= &
&'PITPFCTTUR       FCTTUR                    TEM' &
&//'PERATURE : DIFFUSION VERTICALE                ' &
&//'           K/day          85.99506148113663   0'
cdlisc(031)= &
&'PITPFCTTURCONV   FCTTURCONV                TEM' &
&//'PERATURE : PROCESSUS CONVECTIFS TURBULENTS    ' &
&//'           K/day          85.99506148113663   0'
cdlisc(032)= &
&'PITPFCTVTURB     FCTVTURB                  TEM' &
&//'PERATURE : TURBULENCE (VTURB)                 ' &
&//'           K/day          85.99506148113663   0'
cdlisc(033)= &
&'PITPFCTWETG      FCTWETG                   TEM' &
&//'PERATURE : WET GROWTH (WETG)                  ' &
&//'           K/day          85.99506148113663   0'
cdlisc(034)= &
&'PITPFKKFLUDUAPLUIFKKFLUDUAPLUI             ENE' &
&//'RGIE CIN : VARIATION DE MASSE DUE AUX PRECIPIT' &
&//'ATIONS     J/kg/day             86400.000000  0'
cdlisc(035)= &
&'DITPFKKFLUVERTDYNFKKFLUVERTDYN             ENE' &
&//'RGIE CIN : FLUX VERTICAL DYNAMIQUE            ' &
&//'           J/kg/day             86400.000000  0'
cdlisc(036)= &
&'DITDFPPFLUVERTDYNFPPFLUVERTDYN             PRE' &
&//'SSION    : FLUX VERTICAL DYNAMIQUE            ' &
&//'           Pa/day              847294.560000  0'
cdlisc(037)= &
&'PITDFPPSUMFPL    FPPSUMFPL                 PRE' &
&//'SSION    : VARIATION DE MASSE DUE AUX PRECIPIT' &
&//'ATIONS     Pa/day              847294.560000  0'
cdlisc(038)= &
&'DITPFQLFLUVERTDYNFQLFLUVERTDYN             EAU' &
&//' LIQUIDE : FLUX VERTICAL DYNAMIQUE            ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(039)= &
&'PITPFQLTUR       FQLTUR                    EAU' &
&//' LIQUIDE : DIFFUSION VERTICALE                ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(040)= &
&'PITPFQLTURCONV   FQLTURCONV                EAU' &
&//' LIQUIDE : PROCESSUS CONVECTIFS TURBULENTS    ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(041)= &
&'AITPFQLTURQNEGAT FQLTURQNEGAT              EAU' &
&//' LIQUIDE : CORRECTION DES HUMIDITES NEGATIVES ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(042)= &
&'DITPFQNFLUVERTDYNFQNFLUVERTDYN             EAU' &
&//' NEIGE   : FLUX VERTICAL DYNAMIQUE            ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(043)= &
&'PITPFQNTUR       FQNTUR                    EAU' &
&//' NEIGE   : DIFFUSION VERTICALE                ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(044)= &
&'PITPFQNTURCONV   FQNTURCONV                EAU' &
&//' NEIGE   : PROCESSUS CONVECTIFS TURBULENTS    ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(045)= &
&'AITPFQNTURQNEGAT FQNTURQNEGAT              EAU' &
&//' NEIGE   : CORRECTION DES HUMIDITES NEGATIVES ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(046)= &
&'PITPFQTCONDECOL  FQTCONDECOL               EAU' &
&//'         : CONDENSATION CONVECTIVE LIQUIDE    ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(047)= &
&'PITPFQTCONDECON  FQTCONDECON               EAU' &
&//'         : CONDENSATION CONVECTIVE NEIGEUSE   ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(048)= &
&'PITPFQTCONDESTL  FQTCONDESTL               EAU' &
&//'         : CONDENSATION STRATIFORME LIQUIDE   ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(049)= &
&'PITPFQTCONDESTN  FQTCONDESTN               EAU' &
&//'         : CONDENSATION STRATIFORME NEIGEUSE  ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(050)= &
&'PITPFQTPRECICOL  FQTPRECICOL               EAU' &
&//'         : PRECIP CONV LIQUIDES               ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(051)= &
&'PITPFQTPRECICON  FQTPRECICON               EAU' &
&//'         : PRECIP CONV NEIGEUSES              ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(052)= &
&'PITPFQTPRECISTL  FQTPRECISTL               EAU' &
&//'         : PRECIP STRA LIQUIDES               ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(053)= &
&'PITPFQTPRECISTN  FQTPRECISTN               EAU' &
&//'         : PRECIP STRA NEIGEUSES              ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(054)= &
&'DITPFQVFLUVERTDYNFQVFLUVERTDYN             EAU' &
&//' VAPEUR  : FLUX VERTICAL DYNAMIQUE            ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(055)= &
&'PITPFQVTUR       FQVTUR                    EAU' &
&//' VAPEUR  : DIFFUSION VERTICALE                ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(056)= &
&'PITPFQVTURCONV   FQVTURCONV                EAU' &
&//' VAPEUR  : PROCESSUS CONVECTIFS TURBULENTS    ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(057)= &
&'AITPFQVTURQNEGAT FQVTURQNEGAT              EAU' &
&//' VAPEUR  : CORRECTION DES HUMIDITES NEGATIVES ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(058)= &
&'PITPFTEDISS      FTEDISS                   TKE' &
&//' : DISSIPATION (DISS)                         ' &
&//'           J/kg/day             86400000.000  0'
cdlisc(059)= &
&'PITPFTEDYPRO     FTEDYPRO                  TKE' &
&//' : DYNAMICAL PRODUCTION (DYPRO)               ' &
&//'           J/kg/day             86400000.000  0'
cdlisc(060)= &
&'PITPFTETERMPRO   FTETERMPRO                TKE' &
&//' : THERMAL PRODUCTION (TERMPRO)               ' &
&//'           J/kg/day             86400000.000  0'
cdlisc(061)= &
&'PITPFTETURB      FTETURB                   TKE' &
&//' : TURBULENCE (TURB)                          ' &
&//'           J/kg/day             86400000.000  0'
cdlisc(062)= &
&'PITPFUUFLUDUAPLUIFUUFLUDUAPLUI             VEN' &
&//'T ZONAL  : VARIATION DE MASSE DUE AUX PRECIPIT' &
&//'ATIONS     m/s/day              86400.000000  0'
cdlisc(063)= &
&'DITPFUUFLUVERTDYNFUUFLUVERTDYN             VEN' &
&//'T ZONAL  : FLUX VERTICAL DYNAMIQUE            ' &
&//'           m/s/day              86400.000000  0'
cdlisc(064)= &
&'PITPFUUMESO      FUUMESO                   VEN' &
&//'T ZONAL  : DRAG MESOSPHERIQUE                 ' &
&//'           m/s/day              86400.000000  0'
cdlisc(065)= &
&'PITPFUUONDEGREL  FUUONDEGREL               VEN' &
&//'T ZONAL  : ONDES DE RELIEF                    ' &
&//'           m/s/day              86400.000000  0'
cdlisc(066)= &
&'PITPFUUTUR       FUUTUR                    VEN' &
&//'T ZONAL  : DIFFUSION VERTICALE                ' &
&//'           m/s/day              86400.000000  0'
cdlisc(067)= &
&'PITPFUUTURCONV   FUUTURCONV                VEN' &
&//'T ZONAL  : PROCESSUS CONVECTIFS TURBULENTS    ' &
&//'           m/s/day              86400.000000  0'
cdlisc(068)= &
&'PITPFVVFLUDUAPLUIFVVFLUDUAPLUI             VEN' &
&//'T MERID  : VARIATION DE MASSE DUE AUX PRECIPIT' &
&//'ATIONS     m/s/day              86400.000000  0'
cdlisc(069)= &
&'DITPFVVFLUVERTDYNFVVFLUVERTDYN             VEN' &
&//'T MERID  : FLUX VERTICAL DYNAMIQUE            ' &
&//'           m/s/day              86400.000000  0'
cdlisc(070)= &
&'PITPFVVMESO      FVVMESO                   VEN' &
&//'T MERID  : DRAG MESOSPHERIQUE                 ' &
&//'           m/s/day              86400.000000  0'
cdlisc(071)= &
&'PITPFVVONDEGREL  FVVONDEGREL               VEN' &
&//'T MERID  : ONDES DE RELIEF                    ' &
&//'           m/s/day              86400.000000  0'
cdlisc(072)= &
&'PITPFVVTUR       FVVTUR                    VEN' &
&//'T MERID  : DIFFUSION VERTICALE                ' &
&//'           m/s/day              86400.000000  0'
cdlisc(073)= &
&'PITPFVVTURCONV   FVVTURCONV                VEN' &
&//'T MERID  : PROCESSUS CONVECTIFS TURBULENTS    ' &
&//'           m/s/day              86400.000000  0'
cdlisc(074)= &
&'VICDPPP          PPP                       PRE' &
&//'SSION    : CUMUL TEMPOREL                     ' &
&//'           Pa                       9.806650  0'
cdlisc(075)= &
&'DGIXTA1DELTAP    VPP1         VPP0         MOM' &
&//' ANG A1  : TENDANCE DE PRESSION               ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(076)= &
&'DGIXTA2DELTAP    VPP1         VPP0         MOM' &
&//' ANG A2  : TENDANCE DE PRESSION               ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(077)= &
&'DGIXTA3DELTAP    VPP1         VPP0         MOM' &
&//' ANG A3  : TENDANCE DE PRESSION               ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(078)= &
&'DIIPTCTCONVERSI2 TCTCONVERSI2              TEM' &
&//'PERATURE : CONVERSION ADIABATIQUE EN POTENT > ' &
&//'EN INTERNE K/day          85.99506148113663   0'
cdlisc(079)= &
&'PIIPTCTCONVERSI3 TCTCONVERSI3              TEM' &
&//'PERATURE : CONVERSION EN POT PRECIP > EN INTER' &
&//'NE         K/day          85.99506148113663   0'
cdlisc(080)= &
&'DGIXTCTDELTAP    VPP1         VPP0         TEM' &
&//'PERATURE : TENDANCE DE PRESSION               ' &
&//'           K/day          85.99506148113663   0'
cdlisc(081)= &
&'DIIPTCTDIVFLUHOR TCTDIVFLUHOR              TEM' &
&//'PERATURE : DIVERGENCE DES FLUX HORIZONTAUX    ' &
&//'           K/day          85.99506148113663   0'
cdlisc(082)= &
&'DGIXTEPDELTAP    VPP1         VPP0         Z  ' &
&//'         : TENDANCE DE PRESSION               ' &
&//'           m/day                 8810.348000  0'
cdlisc(083)= &
&'DIIPTEPDIVFLUHOR TEPDIVFLUHOR              Z  ' &
&//'         : DIVERGENCE DES FLUX HORIZONTAUX    ' &
&//'           m/day                 8810.348000  0'
cdlisc(084)= &
&'DIIPTKKCONVERSI1 TKKCONVERSI1              ENE' &
&//'RGIE CIN : CONVERSION POTENTIEL+PRESSION > EN ' &
&//'CIN        J/kg/day             86400.000000  0'
cdlisc(085)= &
&'DGIXTKKDELTAP    VPP1         VPP0         ENE' &
&//'RGIE CIN : TENDANCE DE PRESSION               ' &
&//'           J/kg/day             86400.000000  0'
cdlisc(086)= &
&'PIIPTKKDISSIPCONVTKKDISSIPCONV             ENE' &
&//'RGIE CIN : DISSIPATION CONVECTIVE             ' &
&//'           J/kg/day             86400.000000  0'
cdlisc(087)= &
&'PIIPTKKDISSIPGRELTKKDISSIPGREL             ENE' &
&//'RGIE CIN : DISSIPATION DUE AUX ONDES DE RELIEF' &
&//'           J/kg/day             86400.000000  0'
cdlisc(088)= &
&'PIIPTKKDISSIPMESOTKKDISSIPMESO             ENE' &
&//'RGIE CIN : DISSIPATION MESOSPHERIQUE          ' &
&//'           J/kg/day             86400.000000  0'
cdlisc(089)= &
&'PIIPTKKDISSIPTUR TKKDISSIPTUR              ENE' &
&//'RGIE CIN : DISSIPATION TURBULENTE             ' &
&//'           J/kg/day             86400.000000  0'
cdlisc(090)= &
&'DIIPTKKDIVFLUHOR TKKDIVFLUHOR              ENE' &
&//'RGIE CIN : DIVERGENCE DES FLUX HORIZONTAUX    ' &
&//'           J/kg/day             86400.000000  0'
cdlisc(091)= &
&'DIIITPPDIVFLUHOR TPPDIVFLUHOR              PRE' &
&//'SSION    : DIVERGENCE DES FLUX HORIZONTAUX    ' &
&//'           Pa/day              847294.560000  0'
cdlisc(092)= &
&'DIIPTQLDIVFLUHOR TQLDIVFLUHOR              EAU' &
&//' LIQUIDE : DIVERGENCE DES FLUX HORIZONTAUX    ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(093)= &
&'DIIPTQNDIVFLUHOR TQNDIVFLUHOR              EAU' &
&//' NEIGE   : DIVERGENCE DES FLUX HORIZONTAUX    ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(094)= &
&'DGIXTQVDELTAP    VPP1         VPP0         EAU' &
&//' VAPEUR  : TENDANCE DE PRESSION               ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(095)= &
&'DIIPTQVDIVFLUHOR TQVDIVFLUHOR              EAU' &
&//' VAPEUR  : DIVERGENCE DES FLUX HORIZONTAUX    ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(096)= &
&'DGIXTSSDELTAP    VPP1         VPP0         ENT' &
&//'ROPIE    : TENDANCE DE PRESSION               ' &
&//'           J/kg/K/day           86400.000000  0'
cdlisc(097)= &
&'DGIXTUUDELTAP    VPP1         VPP0         VEN' &
&//'T ZONAL  : TENDANCE DE PRESSION               ' &
&//'           m/s/day              86400.000000  0'
cdlisc(098)= &
&'DIIPTUUDIVFLUHOR TUUDIVFLUHOR              VEN' &
&//'T ZONAL  : DIVERGENCE DES FLUX HORIZONTAUX    ' &
&//'           m/s/day              86400.000000  0'
cdlisc(099)= &
&'DIIPTUUFFVGADPSG TUUFFVGADPSG              VEN' &
&//'T ZONAL  : CORIOLIS + GRAVITE + GRAD PRESSION ' &
&//'           m/s/day              86400.000000  0'
cdlisc(100)= &
&'DGIXTVVDELTAP    VPP1         VPP0         VEN' &
&//'T MERID  : TENDANCE DE PRESSION               ' &
&//'           m/s/day              86400.000000  0'
cdlisc(101)= &
&'DIIPTVVDIVFLUHOR TVVDIVFLUHOR              VEN' &
&//'T MERID  : DIVERGENCE DES FLUX HORIZONTAUX    ' &
&//'           m/s/day              86400.000000  0'
cdlisc(102)= &
&'DIIPTVVFFUGADPSG TVVFFUGADPSG              VEN' &
&//'T MERID  : CORIOLIS + GRAVITE + GRAD PRESSION ' &
&//'           m/s/day              86400.000000  0'
cdlisc(103)= &
&'VII0VCT0         VCT0                      TEM' &
&//'PERATURE : DIAGNOSTIC INITIAL                 ' &
&//'           K              0.0009953132115872  0'
cdlisc(104)= &
&'VII1VCT1         VCT1                      TEM' &
&//'PERATURE : DIAGNOSTIC FINAL                   ' &
&//'           K              0.0009953132115872  0'
cdlisc(105)= &
&'VII0VEP0         VEP0                      Z  ' &
&//'         : DIAGNOSTIC INITIAL                 ' &
&//'           m                         .101972  0'
cdlisc(106)= &
&'VII1VEP1         VEP1                      Z  ' &
&//'         : DIAGNOSTIC FINAL                   ' &
&//'           m                         .101972  0'
cdlisc(107)= &
&'VII0VHR0         VHR0                      HUM' &
&//' RELATIVE: DIAGNOSTIC INITIAL                 ' &
&//'           sans                     1.000000  0'
cdlisc(108)= &
&'VII1VHR1         VHR1                      HUM' &
&//' RELATIVE: DIAGNOSTIC FINAL                   ' &
&//'           sans                     1.000000  0'
cdlisc(109)= &
&'VII0VKK0         VKK0                      ENE' &
&//'RGIE CIN : DIAGNOSTIC INITIAL                 ' &
&//'           J/kg                     1.000000  0'
cdlisc(110)= &
&'VII1VKK1         VKK1                      ENE' &
&//'RGIE CIN : DIAGNOSTIC FINAL                   ' &
&//'           J/kg                     1.000000  0'
cdlisc(111)= &
&'VII0VNT0         VNT0                      NEB' &
&//'ULOSITE  : DIAGNOSTIC INITIAL                 ' &
&//'           sans                     1.000000  0'
cdlisc(112)= &
&'VII1VNT1         VNT1                      NEB' &
&//'ULOSITE  : DIAGNOSTIC FINAL                   ' &
&//'           sans                     1.000000  0'
cdlisc(113)= &
&'VII0VOM0         VOM0                      OME' &
&//'GA       : DIAGNOSTIC INITIAL                 ' &
&//'           Pa/s                     1.000000  0'
cdlisc(114)= &
&'VII0VOM1         VOM1                      OME' &
&//'GA       : DIAGNOSTIC FINAL                   ' &
&//'           Pa/s                     1.000000  0'
cdlisc(115)= &
&'VICIVPP0         VPP0                      PRE' &
&//'SSION    : DIAGNOSTIC INITIAL                 ' &
&//'           Pa                       9.806650  0'
cdlisc(116)= &
&'VICIVPP1         VPP1                      PRE' &
&//'SSION    : DIAGNOSTIC FINAL                   ' &
&//'           Pa                       9.806650  0'
cdlisc(117)= &
&'VII0VQL0         VQL0                      EAU' &
&//' LIQUIDE : DIAGNOSTIC INITIAL                 ' &
&//'           g/kg                     1000.000  0'
cdlisc(118)= &
&'VII1VQL1         VQL1                      EAU' &
&//' LIQUIDE : DIAGNOSTIC FINAL                   ' &
&//'           g/kg                     1000.000  0'
cdlisc(119)= &
&'VII0VQN0         VQN0                      EAU' &
&//' NEIGE   : DIAGNOSTIC INITIAL                 ' &
&//'           g/kg                     1000.000  0'
cdlisc(120)= &
&'VII1VQN1         VQN1                      EAU' &
&//' NEIGE   : DIAGNOSTIC FINAL                   ' &
&//'           g/kg                     1000.000  0'
cdlisc(121)= &
&'VII0VQV0         VQV0                      EAU' &
&//' VAPEUR  : DIAGNOSTIC INITIAL                 ' &
&//'           g/kg                     1000.000  0'
cdlisc(122)= &
&'VII1VQV1         VQV1                      EAU' &
&//' VAPEUR  : DIAGNOSTIC FINAL                   ' &
&//'           g/kg                     1000.000  0'
cdlisc(123)= &
&'VII0VTE0         VTE0                      TKE' &
&//' : INITIAL VALUE                              ' &
&//'           J/kg                     1.00000   0'
cdlisc(124)= &
&'VII0VTE1         VTE1                      TKE' &
&//' : FINAL VALUE                                ' &
&//'           J/kg                     1.00000   0'
cdlisc(125)= &
&'VII0VUU0         VUU0                      VEN' &
&//'T ZONAL  : DIAGNOSTIC INITIAL                 ' &
&//'           m/s                      1.000000  0'
cdlisc(126)= &
&'VII1VUU1         VUU1                      VEN' &
&//'T ZONAL  : DIAGNOSTIC FINAL                   ' &
&//'           m/s                      1.000000  0'
cdlisc(127)= &
&'VII0VVV0         VVV0                      VEN' &
&//'T MERID  : DIAGNOSTIC INITIAL                 ' &
&//'           m/s                      1.000000  0'
cdlisc(128)= &
&'VII1VVV1         VVV1                      VEN' &
&//'T MERID  : DIAGNOSTIC FINAL                   ' &
&//'           m/s                      1.000000  0'
cdlisc(129)= &
&'    SVGFS                                     ' &
&//'                                              ' &
&//'                                               '
cdlisc(130)= &
&'    SFGFS                                     ' &
&//'                                              ' &
&//'                                               '
cdlisc(131)= &
&'VII0V010         V010                      V. ' &
&//'PASS. 01 : DIAGNOSTIC INITIAL                 ' &
&//'           SI                       1.000000  0'
cdlisc(132)= &
&'VII0V011         V011                      V. ' &
&//'PASS. 01 : DIAGNOSTIC FINAL                   ' &
&//'           SI                       1.000000  0'
cdlisc(133)= &
&'VII0V020         V010                      V. ' &
&//'PASS. 02 : DIAGNOSTIC INITIAL                 ' &
&//'           SI                       1.000000  0'
cdlisc(134)= &
&'VII0V021         V011                      V. ' &
&//'PASS. 02 : DIAGNOSTIC FINAL                   ' &
&//'           SI                       1.000000  0'
cdlisc(135)= &
&'VII0V030         V010                      V. ' &
&//'PASS. 03 : DIAGNOSTIC INITIAL                 ' &
&//'           SI                       1.000000  0'
cdlisc(136)= &
&'VII0V031         V011                      V. ' &
&//'PASS. 03 : DIAGNOSTIC FINAL                   ' &
&//'           SI                       1.000000  0'
cdlisc(137)= &
&'VII0V040         V010                      V. ' &
&//'PASS. 04 : DIAGNOSTIC INITIAL                 ' &
&//'           SI                       1.000000  0'
cdlisc(138)= &
&'VII0V041         V011                      V. ' &
&//'PASS. 04 : DIAGNOSTIC FINAL                   ' &
&//'           SI                       1.000000  0'
cdlisc(139)= &
&'VII0V050         V010                      V. ' &
&//'PASS. 05 : DIAGNOSTIC INITIAL                 ' &
&//'           SI                       1.000000  0'
cdlisc(140)= &
&'VII0V051         V011                      V. ' &
&//'PASS. 05 : DIAGNOSTIC FINAL                   ' &
&//'           SI                       1.000000  0'
cdlisc(141)= &
&'VII0V060         V010                      V. ' &
&//'PASS. 06 : DIAGNOSTIC INITIAL                 ' &
&//'           SI                       1.000000  0'
cdlisc(142)= &
&'VII0V061         V011                      V. ' &
&//'PASS. 06 : DIAGNOSTIC FINAL                   ' &
&//'           SI                       1.000000  0'
cdlisc(143)= &
&'VII0V070         V010                      V. ' &
&//'PASS. 07 : DIAGNOSTIC INITIAL                 ' &
&//'           SI                       1.000000  0'
cdlisc(144)= &
&'VII0V071         V011                      V. ' &
&//'PASS. 07 : DIAGNOSTIC FINAL                   ' &
&//'           SI                       1.000000  0'
cdlisc(145)= &
&'VII0V080         V010                      V. ' &
&//'PASS. 08 : DIAGNOSTIC INITIAL                 ' &
&//'           SI                       1.000000  0'
cdlisc(146)= &
&'VII0V081         V011                      V. ' &
&//'PASS. 08 : DIAGNOSTIC FINAL                   ' &
&//'           SI                       1.000000  0'
cdlisc(147)= &
&'VII0VA10         VA10                      MOM' &
&//' ANG A1  : DIAGNOSTIC INITIAL                 ' &
&//'           m**2/s                   1.000000 -6'
cdlisc(148)= &
&'VII1VA11         VA11                      MOM' &
&//' ANG A1  : DIAGNOSTIC FINAL                   ' &
&//'           m**2/s                   1.000000 -6'
cdlisc(149)= &
&'DIIPTA1ADJUST    TA1ADJUST                 MOM' &
&//' ANG A1  : FORCE D AJUSTEMENT                 ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(150)= &
&'BIIPTA1COMPLEMENTTA1COMPLEMENT             MOM' &
&//' ANG A1  : TERME COMPLEMENT                   ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(151)= &
&'BNIIVA1D         VA11         VA10         MOM' &
&//' ANG A1  : FINAL - INITAL                     ' &
&//'           m**2/s                   1.000000 -6'
cdlisc(152)= &
&'DIIPTA1DIVFLUHOR TA1DIVFLUHOR              MOM' &
&//' ANG A1  : DIVERGENCE DES FLUX HORIZONTAUX    ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(153)= &
&'BGIMVA1F         VA11         VA10         MOM' &
&//' ANG A1  : TENDANCE MOYENNE                   ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(154)= &
&'PITPFA1FLUDUAPLUIFA1FLUDUAPLUI             MOM' &
&//' ANG A1  : PRECIPITATIONS                     ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(155)= &
&'DITPFA1FLUVERTDYNFA1FLUVERTDYN             MOM' &
&//' ANG A1  : FLUX VERTICAL DYNAMIQUE            ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(156)= &
&'PITPFA1GRAV      FA1GRAV                   MOM' &
&//' ANG A1  : FORCE DUE AU RELIEF                ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(157)= &
&'BUIIVA1M         VA11         VA10         MOM' &
&//' ANG A1  : TENDANCE MOYENNE                   ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(158)= &
&'DIIPTA1NONAX     TA1NONAX                  MOM' &
&//' ANG A1  : MOMENTS NON AXIAUX                 ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(159)= &
&'PITPFA1ONDEGREL  FA1ONDEGREL               MOM' &
&//' ANG A1  : ONDES DE RELIEF                    ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(160)= &
&'BIIPTA1PRINCIPAL TA1PRINCIPAL              MOM' &
&//' ANG A1  : TERME PRINCIPAL                    ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(161)= &
&'PITPFA1TUR       FA1TUR                    MOM' &
&//' ANG A1  : DIFFUSION VERTICALE                ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(162)= &
&'PITPFA1TURCONV   FA1TURCONV                MOM' &
&//' ANG A1  : PROCESSUS CONVECTIFS TURBULENTS    ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(163)= &
&'VII0VA20         VA20                      MOM' &
&//' ANG A2  : DIAGNOSTIC INITIAL                 ' &
&//'           m**2/s                   1.000000 -6'
cdlisc(164)= &
&'VII1VA21         VA21                      MOM' &
&//' ANG A2  : DIAGNOSTIC FINAL                   ' &
&//'           m**2/s                   1.000000 -6'
cdlisc(165)= &
&'DIIPTA2ADJUST    TA2ADJUST                 MOM' &
&//' ANG A2  : FORCE D AJUSTEMENT                 ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(166)= &
&'BIIPTA2COMPLEMENTTA2COMPLEMENT             MOM' &
&//' ANG A2  : TERME COMPLEMENT                   ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(167)= &
&'BNIIVA2D         VA21         VA20         MOM' &
&//' ANG A2  : FINAL - INITAL                     ' &
&//'           m**2/s                   1.000000 -6'
cdlisc(168)= &
&'DIIPTA2DIVFLUHOR TA2DIVFLUHOR              MOM' &
&//' ANG A2  : DIVERGENCE DES FLUX HORIZONTAUX    ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(169)= &
&'BGIMVA2F         VA21         VA20         MOM' &
&//' ANG A2  : TENDANCE MOYENNE                   ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(170)= &
&'PITPFA2FLUDUAPLUIFA2FLUDUAPLUI             MOM' &
&//' ANG A2  : PRECIPITATIONS                     ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(171)= &
&'DITPFA2FLUVERTDYNFA2FLUVERTDYN             MOM' &
&//' ANG A2  : FLUX VERTICAL DYNAMIQUE            ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(172)= &
&'PITPFA2GRAV      FA2GRAV                   MOM' &
&//' ANG A2  : FORCE DUE AU RELIEF                ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(173)= &
&'BUIIVA2M         VA21         VA20         MOM' &
&//' ANG A2  : TENDANCE MOYENNE                   ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(174)= &
&'DIIPTA2NONAX     TA2NONAX                  MOM' &
&//' ANG A2  : MOMENTS NON AXIAUX                 ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(175)= &
&'PITPFA2ONDEGREL  FA2ONDEGREL               MOM' &
&//' ANG A2  : ONDES DE RELIEF                    ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(176)= &
&'BIIPTA2PRINCIPAL TA2PRINCIPAL              MOM' &
&//' ANG A2  : TERME PRINCIPAL                    ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(177)= &
&'PITPFA2TUR       FA2TUR                    MOM' &
&//' ANG A2  : DIFFUSION VERTICALE                ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(178)= &
&'PITPFA2TURCONV   FA2TURCONV                MOM' &
&//' ANG A2  : PROCESSUS CONVECTIFS TURBULENTS    ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(179)= &
&'VII0VA30         VA30                      MOM' &
&//' ANG A3  : DIAGNOSTIC INITIAL                 ' &
&//'           m**2/s                   1.000000 -6'
cdlisc(180)= &
&'VII1VA31         VA31                      MOM' &
&//' ANG A3  : DIAGNOSTIC FINAL                   ' &
&//'           m**2/s                   1.000000 -6'
cdlisc(181)= &
&'DIIPTA3ADJUST    TA3ADJUST                 MOM' &
&//' ANG A3  : FORCE D AJUSTEMENT                 ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(182)= &
&'BIIPTA3COMPLEMENTTA3COMPLEMENT             MOM' &
&//' ANG A3  : TERME COMPLEMENT                   ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(183)= &
&'BNIIVA3D         VA31         VA30         MOM' &
&//' ANG A3  : FINAL - INITAL                     ' &
&//'           m**2/s                   1.000000 -6'
cdlisc(184)= &
&'DIIPTA3DIVFLUHOR TA3DIVFLUHOR              MOM' &
&//' ANG A3  : DIVERGENCE DES FLUX HORIZONTAUX    ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(185)= &
&'BGIMVA3F         VA31         VA30         MOM' &
&//' ANG A3  : TENDANCE MOYENNE                   ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(186)= &
&'PITPFA3FLUDUAPLUIFA3FLUDUAPLUI             MOM' &
&//' ANG A3  : PRECIPITATIONS                     ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(187)= &
&'DITPFA3FLUVERTDYNFA3FLUVERTDYN             MOM' &
&//' ANG A3  : FLUX VERTICAL DYNAMIQUE            ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(188)= &
&'PITPFA3GRAV      FA3GRAV                   MOM' &
&//' ANG A3  : FORCE DUE AU RELIEF                ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(189)= &
&'BUIIVA3M         VA31         VA30         MOM' &
&//' ANG A3  : TENDANCE MOYENNE                   ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(190)= &
&'PITPFA3ONDEGREL  FA3ONDEGREL               MOM' &
&//' ANG A3  : ONDES DE RELIEF                    ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(191)= &
&'BIIPTA3PRINCIPAL TA3PRINCIPAL              MOM' &
&//' ANG A3  : TERME PRINCIPAL                    ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(192)= &
&'PITPFA3TUR       FA3TUR                    MOM' &
&//' ANG A3  : DIFFUSION VERTICALE                ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(193)= &
&'PITPFA3TURCONV   FA3TURCONV                MOM' &
&//' ANG A3  : PROCESSUS CONVECTIFS TURBULENTS    ' &
&//'           m**2/s/day           86400.000000 -6'
cdlisc(194)= &
&'BIIPTCTCOMPLEMENTTCTCOMPLEMENT             TEM' &
&//'PERATURE : TERME COMPLEMENT                   ' &
&//'           K/day          85.99506148113663   0'
cdlisc(195)= &
&'BNIIVCTD         VCT1         VCT0         TEM' &
&//'PERATURE : FINAL - INITAL                     ' &
&//'           K              0.0009953132115872  0'
cdlisc(196)= &
&'BSIPTCTEVAPPCO   TCTEVAPPCOL  TCTEVAPPCON  TEM' &
&//'PERATURE : EVAPORATION CONVECTIVE             ' &
&//'           K/day          85.99506148113663   0'
cdlisc(197)= &
&'AIIPTCTEVAPPCOL  TCTEVAPPCOL               TEM' &
&//'PERATURE : EVAPORATION CONVECTIVE LIQUIDE     ' &
&//'           K/day          85.99506148113663   0'
cdlisc(198)= &
&'AIIPTCTEVAPPCON  TCTEVAPPCON               TEM' &
&//'PERATURE : EVAPORATION CONVECTIVE NEIGEUSE    ' &
&//'           K/day          85.99506148113663   0'
cdlisc(199)= &
&'BSIPTCTEVAPPST   TCTEVAPPSTL  TCTEVAPPSTN  TEM' &
&//'PERATURE : EVAPORATION STATIFORME             ' &
&//'           K/day          85.99506148113663   0'
cdlisc(200)= &
&'AIIPTCTEVAPPSTL  TCTEVAPPSTL               TEM' &
&//'PERATURE : EVAPORATION STRATIFORME LIQUIDE    ' &
&//'           K/day          85.99506148113663   0'
cdlisc(201)= &
&'AIIPTCTEVAPPSTN  TCTEVAPPSTN               TEM' &
&//'PERATURE : EVAPORATION STRATIFORME NEIGEUSE   ' &
&//'           K/day          85.99506148113663   0'
cdlisc(202)= &
&'BGIMVCTF         VCT1         VCT0         TEM' &
&//'PERATURE : TENDANCE MOYENNE                   ' &
&//'           K/day          85.99506148113663   0'
cdlisc(203)= &
&'BSIPTCTFONTP     TCTFONTPCO   TCTFONTPST   TEM' &
&//'PERATURE : FONTE DES PRECIPITATIONS           ' &
&//'           K/day          85.99506148113663   0'
cdlisc(204)= &
&'AIIPTCTFONTPCO   TCTFONTPCO                TEM' &
&//'PERATURE : FONTE PRECIPITATIONS CONVECTIVES   ' &
&//'           K/day          85.99506148113663   0'
cdlisc(205)= &
&'AIIPTCTFONTPST   TCTFONTPST                TEM' &
&//'PERATURE : FONTE PRECIPITATIONS STRATIFORMES  ' &
&//'           K/day          85.99506148113663   0'
cdlisc(206)= &
&'BSIPTCTFORMPCO   TCTFORMPCOL  TCTFORMPCON  TEM' &
&//'PERATURE : FORMATION PREC CONVECTIVES         ' &
&//'           K/day          85.99506148113663   0'
cdlisc(207)= &
&'AIIPTCTFORMPCOL  TCTFORMPCOL               TEM' &
&//'PERATURE : FORMATION PREC CONVECTIVES LIQUIDES' &
&//'           K/day          85.99506148113663   0'
cdlisc(208)= &
&'AIIPTCTFORMPCON  TCTFORMPCON               TEM' &
&//'PERATURE : FORMATION PREC CONVECTIVES NEIGEUSE' &
&//'S          K/day          85.99506148113663   0'
cdlisc(209)= &
&'BSIPTCTFORMPST   TCTFORMPSTL  TCTFORMPSTN  TEM' &
&//'PERATURE : FORMATION PREC STRATIFORMES        ' &
&//'           K/day          85.99506148113663   0'
cdlisc(210)= &
&'AIIPTCTFORMPSTL  TCTFORMPSTL               TEM' &
&//'PERATURE : FORMATION PREC STRATIFORMES LIQUIDE' &
&//'S          K/day          85.99506148113663   0'
cdlisc(211)= &
&'AIIPTCTFORMPSTN  TCTFORMPSTN               TEM' &
&//'PERATURE : FORMATION PREC STRATIFORMES NEIGEUS' &
&//'ES         K/day          85.99506148113663   0'
cdlisc(212)= &
&'BUIIVCTM         VCT1         VCT0         TEM' &
&//'PERATURE : TENDANCE MOYENNE                   ' &
&//'           K/day          85.99506148113663   0'
cdlisc(213)= &
&'BSTPFCTPRECICO   FCTPRECICOL  FCTPRECICON  TEM' &
&//'PERATURE : PRECIP CONVECTIVES                 ' &
&//'           K/day          85.99506148113663   0'
cdlisc(214)= &
&'BIIPTCTPRINCIPAL TCTPRINCIPAL              TEM' &
&//'PERATURE : TERME PRINCIPAL                    ' &
&//'           K/day          85.99506148113663   0'
cdlisc(215)= &
&'BSTPFCTRAY       FCTRAYSOL1   FCTRAYTER1   TEM' &
&//'PERATURE : RAYONNEMENT                        ' &
&//'           K/day          85.99506148113663   0'
cdlisc(216)= &
&'BIIPTEPCOMPLEMENTTEPCOMPLEMENT             Z  ' &
&//'         : TERME COMPLEMENT                   ' &
&//'           m/day                 8810.348000  0'
cdlisc(217)= &
&'BNIIVEPD         VEP1         VEP0         Z  ' &
&//'         : FINAL - INITAL                     ' &
&//'           m                        0.101972  0'
cdlisc(218)= &
&'BGIMVEPF         VEP1         VEP0         Z  ' &
&//'         : TENDANCE MOYENNE                   ' &
&//'           m/day                 8810.348080  0'
cdlisc(219)= &
&'BUIIVEPM         VEP1         VEP0         Z  ' &
&//'         : TENDANCE MOYENNE                   ' &
&//'           m/day                 8810.348080  0'
cdlisc(220)= &
&'BIIPTEPPRINCIPAL TEPPRINCIPAL              Z  ' &
&//'         : TERME PRINCIPAL                    ' &
&//'           m/day                 8810.348000  0'
cdlisc(221)= &
&'BNIIVHRD         VHR1         VHR0         HUM' &
&//' RELATIVE: FINAL - INITAL                     ' &
&//'           sans                     1.000000  0'
cdlisc(222)= &
&'BGIMVHRF         VHR1         VHR0         HUM' &
&//' RELATIVE: TENDANCE MOYENNE                   ' &
&//'           /day                 86400.000000  0'
cdlisc(223)= &
&'BUIIVHRM         VHR1         VHR0         HUM' &
&//' RELATIVE: TENDANCE MOYENNE                   ' &
&//'           /day                 86400.000000  0'
cdlisc(224)= &
&'BIIPTKKCOMPLEMENTTKKCOMPLEMENT             ENE' &
&//'RGIE CIN : TERME COMPLEMENT                   ' &
&//'           J/kg/day             86400.000000  0'
cdlisc(225)= &
&'BNIIVKKD         VKK1         VKK0         ENE' &
&//'RGIE CIN : FINAL - INITAL                     ' &
&//'           J/kg                     1.000000  0'
cdlisc(226)= &
&'BGIMVKKF         VKK1         VKK0         ENE' &
&//'RGIE CIN : TENDANCE MOYENNE                   ' &
&//'           J/kg/day             86400.000000  0'
cdlisc(227)= &
&'BUIIVKKM         VKK1         VKK0         ENE' &
&//'RGIE CIN : TENDANCE MOYENNE                   ' &
&//'           J/kg/day             86400.000000  0'
cdlisc(228)= &
&'BIIPTKKPRINCIPAL TKKPRINCIPAL              ENE' &
&//'RGIE CIN : TERME PRINCIPAL                    ' &
&//'           J/kg/day             86400.000000  0'
cdlisc(229)= &
&'BNIIVNTD         VNT1         VNT0         NEB' &
&//'ULOSITE  : FINAL - INITIAL                    ' &
&//'           sans                     1.000000  0'
cdlisc(230)= &
&'BUIIVNTM         VNT1         VNT0         NEB' &
&//'ULOSITE  : TENDANCE MOYENNE                   ' &
&//'           /day                 86400.000000  0'
cdlisc(231)= &
&'BNIIVOMD         VOM1         VOM0         OME' &
&//'GA       : FINAL - INITAL                     ' &
&//'           Pa/s                     1.000000  0'
cdlisc(232)= &
&'BGIMVOMF         VOM1         VOM0         OME' &
&//'GA       : TENDANCE MOYENNE                   ' &
&//'           Pa/s/day             86400.000000  0'
cdlisc(233)= &
&'BUIIVOMM         VOM1         VOM0         OME' &
&//'GA       : TENDANCE MOYENNE                   ' &
&//'           Pa/s/day             86400.000000  0'
cdlisc(234)= &
&'BIIITPPCOMPLEMENTTPPCOMPLEMENT             PRE' &
&//'SSION    : TERME COMPLEMENT                   ' &
&//'           Pa/day              847294.560000  0'
cdlisc(235)= &
&'BDCIVPPD         VPP1         VPP0         PRE' &
&//'SSION    : FINAL - INITAL                     ' &
&//'           Pa                       9.806650  0'
cdlisc(236)= &
&'BDCDVPPF         VPP1         VPP0         PRE' &
&//'SSION    : TENDANCE MOYENNE                   ' &
&//'           Pa/day              847294.560000  0'
cdlisc(237)= &
&'BDCVVPPM         VPP1         VPP0         PRE' &
&//'SSION    : TENDANCE MOYENNE                   ' &
&//'           Pa/day              847294.560000  0'
cdlisc(238)= &
&'BIIITPPPRINCIPAL TPPPRINCIPAL              PRE' &
&//'SSION    : TERME PRINCIPAL                    ' &
&//'           Pa/day              847294.560000  0'
cdlisc(239)= &
&'VII0VQC0         VQC0                      EAU' &
&//' CONDENS : DIAGNOSTIC INITIAL                 ' &
&//'           g/kg                     1000.000  0'
cdlisc(240)= &
&'VII1VQC1         VQC1                      EAU' &
&//' CONDENS : DIAGNOSTIC FINAL                   ' &
&//'           g/kg                     1000.000  0'
cdlisc(241)= &
&'BIIPTQCCOMPLEMENTTQCCOMPLEMENT             EAU' &
&//' CONDENS : TERME COMPLEMENT                   ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(242)= &
&'BGIMVQCF         VQC1         VQC0         EAU' &
&//' CONDENS : TENDANCE MOYENNE                   ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(243)= &
&'BUIIVQCM         VQC1         VQC0         EAU' &
&//' CONDENS : TENDANCE MOYENNE                   ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(244)= &
&'BIIPTQCPRINCIPAL TQCPRINCIPAL              EAU' &
&//' CONDENS : TERME PRINCIPAL                    ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(245)= &
&'VICIVQL0CV       VQL0                      EAU' &
&//' LIQUIDE INITIALE : CUMUL VERTICAL            ' &
&//'           g/m2                     1000.000  0'
cdlisc(246)= &
&'VICIVQL1CV       VQL1                      EAU' &
&//' LIQUIDE FINALE : CUMUL VERTICAL              ' &
&//'           g/m2                     1000.000  0'
cdlisc(247)= &
&'VICIVQN0CV       VQN0                      EAU' &
&//' NEIGE INITIALE : CUMUL VERTICAL              ' &
&//'           g/m2                     1000.000  0'
cdlisc(248)= &
&'VICIVQN1CV       VQN1                      EAU' &
&//' NEIGE FINALE : CUMUL VERTICAL                ' &
&//'           g/m2                     1000.000  0'
cdlisc(249)= &
&'VII0VQT0         VQT0                      EAU' &
&//' TOTALE  : DIAGNOSTIC INITIAL                 ' &
&//'           g/kg                     1000.000  0'
cdlisc(250)= &
&'VII1VQT1         VQT1                      EAU' &
&//' TOTALE  : DIAGNOSTIC FINAL                   ' &
&//'           g/kg                     1000.000  0'
cdlisc(251)= &
&'BIIPTQTCOMPLEMENTTQTCOMPLEMENT             EAU' &
&//' TOTALE  : TERME COMPLEMENT                   ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(252)= &
&'BGIMVQTF         VQT1         VQT0         EAU' &
&//' TOTALE  : TENDANCE MOYENNE                   ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(253)= &
&'BUIIVQTM         VQT1         VQT0         EAU' &
&//' TOTALE  : TENDANCE MOYENNE                   ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(254)= &
&'BITPFQTPRECI     FQTPRECI                  EAU' &
&//'         : PRECIPITATIONS TOTALES             ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(255)= &
&'BIIDFQTPRECICOLF FQTPRECICOL               EAU' &
&//'         : PRECIP CONV LIQUIDES               ' &
&//'           mm/day               86400.000000  0'
cdlisc(256)= &
&'BIIDFQTPRECICONF FQTPRECICON               EAU' &
&//'         : PRECIP CONV NEIGEUSES              ' &
&//'           mm/day               86400.000000  0'
cdlisc(257)= &
&'BIIDFQTPRECISTLF FQTPRECISTL               EAU' &
&//'         : PRECIP STRA LIQUIDES               ' &
&//'           mm/day               86400.000000  0'
cdlisc(258)= &
&'BIIDFQTPRECISTNF FQTPRECISTN               EAU' &
&//'         : PRECIP STRA NEIGEUSES              ' &
&//'           mm/day               86400.000000  0'
cdlisc(259)= &
&'BIIPTQTPRINCIPAL TQTPRINCIPAL              EAU' &
&//' TOTALE  : TERME PRINCIPAL                    ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(260)= &
&'VII0VTH0         VTH0                      THE' &
&//'TA       : DIAGNOSTIC INITIAL                 ' &
&//'           K                           1.000  0'
cdlisc(261)= &
&'VII1VTH1         VTH1                      THE' &
&//'TA       : DIAGNOSTIC FINAL                   ' &
&//'           K                           1.000  0'
cdlisc(262)= &
&'BUIIVTHM         VTH1         VTH0         THE' &
&//'TA       : TENDANCE MOYENNE                   ' &
&//'           K/day                   86400.000  0'
cdlisc(263)= &
&'VICIVQV0CV       VQV0                      EAU' &
&//' VAPEUR INITIALE : CUMUL VERTICAL             ' &
&//'           g/m2                     1000.000  0'
cdlisc(264)= &
&'VICIVQV1CV       VQV1                      EAU' &
&//' VAPEUR FINALE : CUMUL VERTICAL               ' &
&//'           g/m2                     1000.000  0'
cdlisc(265)= &
&'BIIPTQVCOMPLEMENTTQVCOMPLEMENT             EAU' &
&//' VAPEUR  : TERME COMPLEMENT                   ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(266)= &
&'BNIIVQVD         VQV1         VQV0         EAU' &
&//' VAPEUR  : FINAL - INITAL                     ' &
&//'           g/kg                     1000.000  0'
cdlisc(267)= &
&'BSIPTQVEVAPPCO   TQVEVAPPCOL  TQVEVAPPCON  EAU' &
&//' VAPEUR  : EVAPORATION CONVECTIVE             ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(268)= &
&'AIIPTQVEVAPPCOL  TQVEVAPPCOL               EAU' &
&//' VAPEUR  : EVAPORATION CONVECTIVE LIQUIDE     ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(269)= &
&'AIIPTQVEVAPPCON  TQVEVAPPCON               EAU' &
&//' VAPEUR  : EVAPORATION CONVECTIVE NEIGEUSE    ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(270)= &
&'BSIPTQVEVAPPST   TQVEVAPPSTL  TQVEVAPPSTN  EAU' &
&//' VAPEUR  : EVAPORATION STATIFORME             ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(271)= &
&'AIIPTQVEVAPPSTL  TQVEVAPPSTL               EAU' &
&//' VAPEUR  : EVAPORATION STRATIFORME LIQUIDE    ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(272)= &
&'AIIPTQVEVAPPSTN  TQVEVAPPSTN               EAU' &
&//' VAPEUR  : EVAPORATION STRATIFORME NEIGEUSE   ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(273)= &
&'BGIMVQVF         VQV1         VQV0         EAU' &
&//' VAPEUR  : TENDANCE MOYENNE                   ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(274)= &
&'BSIPTQVFONTP     TQVFONTPCO   TQVFONTPST   EAU' &
&//' VAPEUR  : FONTE DES PRECIPITATIONS           ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(275)= &
&'AIIPTQVFONTPCO   TQVFONTPCO                EAU' &
&//' VAPEUR  : FONTE DES PRECIPITATIONS CONVECTIVE' &
&//'S          g/kg/day             86400000.000  0'
cdlisc(276)= &
&'AIIPTQVFONTPST   TQVFONTPST                EAU' &
&//' VAPEUR  : FONTE DES PRECIPITATIONS STRATIFORM' &
&//'ES         g/kg/day             86400000.000  0'
cdlisc(277)= &
&'BSIPTQVFORMPCO   TQVFORMPCOL  TQVFORMPCON  EAU' &
&//' VAPEUR  : FORMATION PREC CONVECTIVES         ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(278)= &
&'AIIPTQVFORMPCOL  TQVFORMPCOL               EAU' &
&//' VAPEUR  : FORMATION PREC CONVECTIVES LIQUIDES' &
&//'           g/kg/day             86400000.000  0'
cdlisc(279)= &
&'AIIPTQVFORMPCON  TQVFORMPCON               EAU' &
&//' VAPEUR  : FORMATION PREC CONVECTIVES NEIGEUSE' &
&//'S          g/kg/day             86400000.000  0'
cdlisc(280)= &
&'BSIPTQVFORMPST   TQVFORMPSTL  TQVFORMPSTN  EAU' &
&//' VAPEUR  : FORMATION PREC STRATIFORMES        ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(281)= &
&'AIIPTQVFORMPSTL  TQVFORMPSTL               EAU' &
&//' VAPEUR  : FORMATION PREC STRATIFORMES LIQUIDE' &
&//'S          g/kg/day             86400000.000  0'
cdlisc(282)= &
&'AIIPTQVFORMPSTN  TQVFORMPSTN               EAU' &
&//' VAPEUR  : FORMATION PREC STRATIFORMES NEIGEUS' &
&//'ES         g/kg/day             86400000.000  0'
cdlisc(283)= &
&'BUIIVQVM         VQV1         VQV0         EAU' &
&//' VAPEUR  : TENDANCE MOYENNE                   ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(284)= &
&'BIIPTQVPRINCIPAL TQVPRINCIPAL              EAU' &
&//' VAPEUR  : TERME PRINCIPAL                    ' &
&//'           g/kg/day             86400000.000  0'
cdlisc(285)= &
&'VII0VSS0         VSS0                      ENT' &
&//'ROPIE    : DIAGNOSTIC INITIAL                 ' &
&//'           J/kg/K                   1.000000  0'
cdlisc(286)= &
&'VII1VSS1         VSS1                      ENT' &
&//'ROPIE    : DIAGNOSTIC FINAL                   ' &
&//'           J/kg/K                   1.000000  0'
cdlisc(287)= &
&'BIIPTSSCOMPLEMENTTSSCOMPLEMENT             ENT' &
&//'ROPIE    : TERME COMPLEMENT                   ' &
&//'           J/kg/K/day           86400.000000  0'
cdlisc(288)= &
&'BNIIVSSD         VSS1         VSS0         ENT' &
&//'ROPIE    : FINAL - INITAL                     ' &
&//'           J/kg/K                   1.000000  0'
cdlisc(289)= &
&'PIIPTSSDISSIPCONVTSSDISSIPCONV             ENT' &
&//'ROPIE    : DISSIPATION TURBULENTE CONVECTIVE  ' &
&//'           J/kg/K/day           86400.000000  0'
cdlisc(290)= &
&'PIIPTSSDISSIPGRELTSSDISSIPGREL             ENT' &
&//'ROPIE    : DISSIPATION TURBULENTE ONDES DE REL' &
&//'IEF        J/kg/K/day           86400.000000  0'
cdlisc(291)= &
&'PIIPTSSDISSIPTUR TSSDISSIPTUR              ENT' &
&//'ROPIE    : DISSIPATION TURBULENTE SECHE       ' &
&//'           J/kg/K/day           86400.000000  0'
cdlisc(292)= &
&'DIIPTSSDIVFLUHOR TSSDIVFLUHOR              ENT' &
&//'ROPIE    : DIVERGENCE DES FLUX HORIZONTAUX    ' &
&//'           J/kg/K/day           86400.000000  0'
cdlisc(293)= &
&'BGIMVSSF         VSS1         VSS0         ENT' &
&//'ROPIE    : TENDANCE MOYENNE                   ' &
&//'           J/kg/K/day           86400.000000  0'
cdlisc(294)= &
&'DITPFSSFLUVERTDYNFSSFLUVERTDYN             ENT' &
&//'ROPIE    : FLUX VERTICAL DYNAMIQUE            ' &
&//'           J/kg/K/day           86400.000000  0'
cdlisc(295)= &
&'BUIIVSSM         VSS1         VSS0         ENT' &
&//'ROPIE    : TENDANCE MOYENNE                   ' &
&//'           J/kg/K/day           86400.000000  0'
cdlisc(296)= &
&'PIIPTSSPRECICT   TSSPRECICT                ENT' &
&//'ROPIE    : EFFET PRECIPITATIONS SUR ENTHALPIE ' &
&//'           J/kg/K/day           86400.000000  0'
cdlisc(297)= &
&'PITPFSSPRECISS   FSSPRECISS                ENT' &
&//'ROPIE    : EFFET PRECIPITATIONS SUR ENTROPIE  ' &
&//'           J/kg/K/day           86400.000000  0'
cdlisc(298)= &
&'BIIPTSSPRINCIPAL TSSPRINCIPAL              ENT' &
&//'ROPIE    : TERME PRINCIPAL                    ' &
&//'           J/kg/K/day           86400.000000  0'
cdlisc(299)= &
&'PIIPTSSRAY1      TSSRAY1                   ENT' &
&//'ROPIE    : RAYONNEMENT                        ' &
&//'           J/kg/K/day           86400.000000  0'
cdlisc(300)= &
&'PIIPTSSTURCTTOT  TSSTURCTTOT               ENT' &
&//'ROPIE    : TURBULENCE TOTALE D ENTHALPIE      ' &
&//'           J/kg/K/day           86400.000000  0'
cdlisc(301)= &
&'PIIPTSSTURQVTOT  TSSTURQVTOT               ENT' &
&//'ROPIE    : TURBULENCE TOTALE D HUMIDITE       ' &
&//'           J/kg/K/day           86400.000000  0'
cdlisc(302)= &
&'BIIPTUUCOMPLEMENTTUUCOMPLEMENT             VEN' &
&//'T ZONAL  : TERME COMPLEMENT                   ' &
&//'           m/s/day              86400.000000  0'
cdlisc(303)= &
&'BNIIVUUD         VUU1         VUU0         VEN' &
&//'T ZONAL  : FINAL - INITAL                     ' &
&//'           m/s                      1.000000  0'
cdlisc(304)= &
&'BGIMVUUF         VUU1         VUU0         VEN' &
&//'T ZONAL  : TENDANCE MOYENNE                   ' &
&//'           m/s/day              86400.000000  0'
cdlisc(305)= &
&'BUIIVUUM         VUU1         VUU0         VEN' &
&//'T ZONAL  : TENDANCE MOYENNE                   ' &
&//'           m/s/day              86400.000000  0'
cdlisc(306)= &
&'BIIPTUUPRINCIPAL TUUPRINCIPAL              VEN' &
&//'T ZONAL  : TERME PRINCIPAL                    ' &
&//'           m/s/day              86400.000000  0'
cdlisc(307)= &
&'BIIPTVVCOMPLEMENTTVVCOMPLEMENT             VEN' &
&//'T MERID  : TERME COMPLEMENT                   ' &
&//'           m/s/day              86400.000000  0'
cdlisc(308)= &
&'BNIIVVVD         VVV1         VVV0         VEN' &
&//'T MERID  : FINAL - INITAL                     ' &
&//'           m/s                      1.000000  0'
cdlisc(309)= &
&'BGIMVVVF         VVV1         VVV0         VEN' &
&//'T MERID  : TENDANCE MOYENNE                   ' &
&//'           m/s/day              86400.000000  0'
cdlisc(310)= &
&'BUIIVVVM         VVV1         VVV0         VEN' &
&//'T MERID  : TENDANCE MOYENNE                   ' &
&//'           m/s/day              86400.000000  0'
cdlisc(311)= &
&'BIIPTVVPRINCIPAL TVVPRINCIPAL              VEN' &
&//'T MERID  : TERME PRINCIPAL                    ' &
&//'           m/s/day              86400.000000  0'
cdlisc(312)= &
&'BUIIVTEM         VTE1         VTE0         TKE' &
&//' : MEAN TENDENCY                              ' &
&//'           J/kg/day             86400000.000  0'
 klisc= 312
end
