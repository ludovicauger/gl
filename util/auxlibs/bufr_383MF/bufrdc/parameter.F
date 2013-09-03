C Copyright 1981-2007 ECMWF
C
C Licensed under the GNU Lesser General Public License which
C incorporates the terms and conditions of version 3 of the GNU
C General Public License.
C See LICENSE and gpl-3.0.txt for details.
C
#ifdef MF_DSI
C      Modification MF   04/2010   On garde la dimension de JSEC2=64 
C      au lieu de 4096 pour comptabilite avec les programmes appelants
C
C
      PARAMETER(JSUP =   9,JSEC0=   3,JSEC1= 40,JSEC2=64,JSEC3=   4,
#else
      PARAMETER(JSUP =   9,JSEC0=   3,JSEC1= 40,JSEC2=4096,JSEC3=   4,
#endif
#ifdef _BUFR_JELEM
     1          JSEC4=2,JELEM=_BUFR_JELEM ,JSUBS=400,JCVAL=150 ,JBUFL=512000,
#else
     1          JSEC4=2,JELEM=320000,JSUBS=400,JCVAL=150 ,JBUFL=512000,
#endif
#ifdef JBPW_64
     2          JBPW =  64,JTAB =3000,JCTAB=3000,JCTST=9000,JCTEXT=9000,
#else
     2          JBPW =  32,JTAB =3000,JCTAB=3000,JCTST=9000,JCTEXT=9000,
#endif
#ifdef _BUFR_JWORK
     3          JWORK=_BUFR_JWORK ,JKEY=46, JTMAX=10,JTCLAS=64,JTEL=255)
#else
     3          JWORK=4096000,JKEY=46, JTMAX=10,JTCLAS=64,JTEL=255)
#endif
