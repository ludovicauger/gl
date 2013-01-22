typedef struct first_point_st{  // podaci za pocetnu tocka za neki y
    long int d;  // x na donjoj granici za neki y
    long int g;  // x na gornjoj granici za neki y
    int iz;               // indeks zrake na donjoj tocki
    int ir;               // indeks mjernog volumena u donjoj tocci
    double rr;            // r na kvadrat za donju tocku
    double xxx;           // x'''
    double yyy;           // y'''
} ends_t;

typedef struct ray_inx_st {
    int first;
    int last;
    int inc;

} ray_inx_t;

template < class T >
clssRadarData<T>* clssRadarSweep<T>::ppi2hppi(clssRadarData<T>**out, clssRadarData<T> &in, clssRadarSweepGeometry &g)
// Zamjena za  classCartesianProduct::make()
// PPI -> horizontal projection of PPI.
{
         /*********************************************************/
                      //SetDimensions(int lx, int ly)

//cout<< "ppi2hppi "<<endl;
//cout <<"ppi2hppi "<<endl;
//cout <<"*************"<<endl;

    int     LSx=Geometry().Qn_point(X);
    int     LSy=Geometry().Qn_point(Y);

    T       *XY_buffer=NULL;
    T       **XYprojection=NULL;

    XY_buffer   = (T*)   calloc (LSx*LSy, sizeof(T)   );
    XYprojection = (T **) calloc (    LSy, sizeof(T *) );

    XYprojection[0]=XY_buffer;
    for (int i=1;i<LSy;i++)
    XYprojection[i]=XYprojection[i-1]+LSx;


//           Granice slike u odnosu na ishodište (radar)
    double    Ymax  = Geometry().Qmax(Y);
    double    Ymin  = Geometry().Qmin(Y);
    double    Xmax  = Geometry().Qmax(X);
    double    Xmin  = Geometry().Qmin(X);

//           Položaj radara u prirodi
    double    X0 = 0.5*(Geometry().Qmax(X)+Geometry().Qmin(X));
    double    Y0 = 0.5*(Geometry().Qmax(Y)+Geometry().Qmin(Y));

//           Mjerilo u x i y smjeru. 
    double    m_x = (LSx-1)/(Xmax-Xmin);
    double    m_y = (LSy-1)/(Ymax-Ymin);
//           Korak u smjeru x i y u stvarnoj veličini         
//           Primjedba: općenito bi ih trebalo odrediti za sviaki kvadrant i 
//                      ovisno o x i y (u pixelima). To ovisi o projekciji. 
    double    dX=1.000000/m_x;
    double    dY=1.000000/m_y;

     int      mapOK=1;

     int      verbos=0;
     // data=&d;
     int      dataOK =1;

//             Podaci za udaljenost, u prirodnoj veličini
    int                nu_bin    = g.Qn_point(R);
    double             rmin      = g.Qmin(R);
    double             rmax      = g.Qmax(R);
    double             dr        = g.Qstep(R);
//             Podaci za kut
    int                nu_ray    = g.Qn_point(AZIMUTH);
    int                first_ray = 0;
    double             alpha_min = g.Qmin(AZIMUTH);
    double             alpha_max = g.Qmax(AZIMUTH);
    double             dalpha    = g.Qstep(AZIMUTH);
//             Fixed coordinate
    double             fix_angle = g.Qmin(ELEVATION);   //PPI


    T    *ray_buffer;
    T    **ray;
    int  *ray_lenght;
    int  *ray_first;
         /*********************************************************/
// 1. U ray_buff su sve zrake jednako duge: nu_bin.
// 2. Podaci su 0 osim tamo gdje je neka drua vrijednos; izmedju ray_first i
//    ray_first +length -1.
// 3. ray_first je indeks prvog mjerenja koje nije 0, ray_lenght je broj 
//    podataka za zraku.    
//                  Bumo vidli kaj ispadne!!!!!


    T              **ry;
    int            nuray = nu_ray;
    int            nubin = nu_bin;
    unsigned long  buffer_size = nu_ray * nu_bin;


    ry         =  (T**) calloc (           1, sizeof(T*)  );
    ray_buffer =   (T*) calloc ( buffer_size, sizeof( T ) );
    ray        =  (T**) calloc ( nu_ray,      sizeof(T*)  );
    ray_lenght = (int*) calloc ( nu_ray,      sizeof(int) );
    ray_first  = (int*) calloc ( nu_ray,      sizeof(int) );

    memcpy (  ray_first,  g.SecQ_first( ),  g.Qn_point(AZIMUTH) * sizeof (int) );
    memcpy ( ray_lenght, g.SecQ_length( ),  g.Qn_point(AZIMUTH) * sizeof (int) );

    int i;

//cout <<"buffer_size = "<<buffer_size<<endl;

    for (i=0; i < buffer_size; i++)
    ray_buffer[i] = 0;

    for (i=0; i < nu_ray; i++)
    {
        if (ray_lenght[i] == 0)
        ray_first[i] = nu_bin;
    }

    ray[0] = ray_buffer;
    for ( i = 1 ; i < nu_ray; i++)
    {
//        ray[i] = ray[ i-1 ] + nu_bin;
        ray[i] = ray[ i-1 ] + ray_lenght[i];
    }

    *ry = ray_buffer;
    in.GetData( ry, in.Getsize() );
/*
    for ( i = 1 ; i < nu_ray; i++)
    {
cout << "ray["<<i<<"]: "; 
        for ( int j = 1 ; j < nu_ray; j++)
{
cout << ray[i][j] <<", ";
if (j%8 == 0) cout<<endl;
}
cout<<endl;
    }
*/
/*
    T*  ptbff;
    T*  ptry = *ry;
    for (i=0; i < nu_ray; i++)
    if ( ray_lenght[i] != 0)
    {
        ptbff = (T*)(&ray[ ray_first[i] ]);
        memcpy( ptbff, ptry, ray_lenght[i] * sizeof(T) );
    }
*/

         /*********************************************************/
    double             *r_2 = NULL;  // kvardar udaljenosti
                              // dimenzija: nu_bin+1; prva rmin zadnja rmax
    double             *slope[5]; // u (x''',y''')  
    double             *slope_k[5]; // u (x''',y''')  
                       // 1. kvadrant tg(a)
                       // 2. kvadrant tg(180-a)
                       // 3. kvadrant tg(a)
                       // 4. kvadrant tg(360-a)
                       // 5. onaj kvadrant u kojem se nalaze
                       //    prva i zadnja zraka 
                       //    - ovdje su kutevi od pocetka kvadranta
                       //      do zadnje zrake
                       //    - izmredju prve i zadnje zrake moze 
                       //      biti prazno
//           Broj područja s uzastopnim zrakama, 1 ili 2
    int                parts[4]; // 1 ili 2
//           Indeksi zraka po kvadrantima: za računanje indeksa u listi zraka
    ray_inx_t          ray_inx[5];

//   Granice ekrana u sustavu (i,j)
    long int  imin, imax, jmin, jmax;
    double  i_min, i_max, j_min, j_max;
    double  iii_min[5], iii_max[5], jjj_min[5], jjj_max[5];
//   Koordinate radara u sustavi (i,j)
    long int  i0, j0;
    double    i_0, j_0;
//           Granice za y po kvadrantima .
    long int y_ends[5][2];
//           Granice za i''' po kvadrantima, ovisno o jIV
    ends_t  *x_ends[5];
//           Oznaka za aktivnost kvadranta.
    int active[5];
    int fifth;

    double *ray_x[5];
    int   nry_k[5];

    int    A[5][4];
    int    Ainv[5][4];
    double ZK[5][2];
    double RK[5][2];
    
long int iiii_1[5],jjjj_1[5];
double d_iiii[5],d_jjjj[5];
long int m1[5], m2[5], n1[5], n2[5];
long int d_m[5], d_n[5];

    int      k_alpha_min, k_alpha_max;

         /*********************************************************/
//             void classCartesianProduct<T,T_IN>::Zrake()
{
int verbos=0;
if (verbos)
cout << " *** classCartesianProduct<T,T_IN>::Zrake() *******"<<endl;
    int k, kk, nk;
    int first, last;
    double alpha;
    double alpha1, alpha2;
    int  nry;//nry_k[5];
    int iz;

    fifth=-1;

    for (k=0;k<5;k++)
    {
        ray_inx[k].inc=1;
//        if (slope[k]) free(slope[k]);
        slope[k]=NULL;
        active[k]=0;
    }

    for (k=0;k<5;k++) active[k]=0;


if (verbos){
cout << "this"<<this<<endl;
cout << "alpha_max="<<alpha_max<<endl;
cout << "alpha_min ="<<alpha_min <<endl;
cout << "dalpha="<<dalpha<<endl;
}

    if (alpha_max<alpha_min)
        alpha_max=alpha_max+ 360;
if (verbos)
cout << "1. alpha_max="<<alpha_max<<endl;

    alpha  =  alpha_min - 0.5 * dalpha;
    if (alpha<0)
    {
        alpha  =  alpha + 360;
        alpha_min  =  alpha_min +360;
        alpha_max= alpha_max+ 360;
    }
if (verbos) {
cout << "2. alpha_max="<<alpha_max<<endl;
cout << "2. alpha_min ="<<alpha_min <<endl;
}

    alpha_max= alpha_max +  0.5 * dalpha;
if (verbos)
cout << "3. alpha_max="<<alpha_max<<endl;

    if (alpha_max>alpha_min+360)
        alpha_max=alpha+360;
if (verbos) {
cout << "4. alpha_max="<<alpha_max<<endl;

cout << "======================"<<endl;
cout << "alpha_max="<<alpha_max<<endl;
cout << "alpha_min ="<<alpha_min <<endl;
cout << "dalpha="<<dalpha<<endl;
cout << "alpha="<<alpha<<endl;
}


    k=static_cast<int>(floor(alpha/90));
    kk=k;
    nk=0;
    nry=0;
    last=0;
    first=0;

if (verbos)
cout << "k="<<k<<endl;

// ***** petlja po kvadrantima

    while ( alpha < alpha_max )
    {

        nk++;
        if(nk==5)
        {
           fifth=k;
           kk=4;
        }
        else
        kk=k;

        ray_inx[kk].first = first;

        alpha1= k*90.0000;
        alpha2= (k+1)*90.00000;

if (verbos) {
cout << "alpha1="<<alpha1<<endl;
cout << "alpha2="<<alpha2<<endl;
}
        active[kk]=1;

        if ( alpha2>alpha_max )
        nry_k[kk]=nry+ static_cast<int>(floor(( alpha_max - alpha) / dalpha ) );
        else
        nry_k[kk]=nry+ static_cast<int>(floor(( alpha2 - alpha) / dalpha ) )+1;

if (verbos)
cout << "nry_k["<<kk<<"]="<<nry_k[kk]<<endl;

        slope_k[kk]=(double*)calloc(nry_k[kk]+1,sizeof(double));

if (verbos)
cout << "nry*" <<nry<<endl;

        if(nry==1)
        {
            slope_k[kk][0]=0;
if (verbos)
cout << "slope_k["<<kk<<"][0]"<<slope_k[kk][0]<<endl;
        }

        for (iz=nry; iz<nry_k[kk];iz++)
        {
            slope_k[kk][iz]=tan( ( alpha - alpha1 ) *PI/180 );
if (verbos) {
cout << "alpha="<<alpha;
cout << "  slope_k["<<kk<<"]["<<iz <<"]"<<slope_k[kk][iz]<<endl;
}
            alpha= alpha + dalpha;
        }
        if ( alpha2>alpha_max )
            slope_k[kk][iz]=tan( ( alpha - alpha1 ) *PI/180 );
        else
            slope_k[kk][iz]=-1;
        last=static_cast<int>(floor(( alpha - alpha_min) / dalpha ) );
if (verbos) {
cout << "alpha="<<alpha;
cout << "  slope_k["<<kk<<"]["<<iz <<"]"<<slope_k[kk][iz]<<endl;
}
        if ( alpha-dalpha < alpha2)
            first = last;
        else
            first =static_cast<int>(floor(( alpha - alpha_min) / dalpha ) );

        ray_inx[kk].last= last;
if (verbos) {
cout << "ray_inx[kk].first= "<<ray_inx[kk].first;
cout << "ray_inx[kk].last= "<< ray_inx[kk].last<<endl;
}
        if ( 0 == ( k=(k+1)%4 )  )
        {
           alpha = alpha -360;
           alpha_max = alpha_max - 360;
           alpha_min = alpha_min - 360;
        }

        nry=1;

    }
}// Zrake()

         /*********************************************************/

//   Priprema()
{
//        VELIČINE KARAKTERISTIČNE ZA MJERENJE

// **** koordinat sustav radara, (x''',y''') 
//  ********************************************************** Računanje r^2
     //   Lokalne varijable
     int i;
     double r_dr, dr_2;

     if (r_2) free(r_2);
     r_2=(double*)calloc(nu_bin+1,sizeof(double));
     r_2[0]=rmin*rmin*cos(fix_angle*PI/180)*cos(fix_angle*PI/180);
     i=0;
//     printf("r_2[%3d]=%f\n",i,r_2[i]);
     r_dr=rmin*dr*cos(fix_angle*PI/180)*cos(fix_angle*PI/180);
     dr_2=dr*dr*cos(fix_angle*PI/180)
                *cos(fix_angle*PI/180);
     for (i=1;i<nu_bin+1;i++)
     {
         r_2[i]=r_2[i-1]+r_dr+r_dr+dr_2;
         r_dr=r_dr+dr_2;
     }

//   Operator A  (rotacija)
//   ------- 1. stupac -----------   ------ 2. stupac ------------    
     A[0][0]= 1;  A[0][1]= 0;        A[0][2]= 0;  A[0][3]= 1;
     A[1][0]= 0;  A[1][1]=-1;        A[1][2]= 1;  A[1][3]= 0;
     A[2][0]=-1;  A[2][1]= 0;        A[2][2]= 0;  A[2][3]=-1;
     A[3][0]= 0;  A[3][1]= 1;        A[3][2]=-1;  A[3][3]= 0;
//   Operator A^(-1) 
//   ------- 1. stupac -----------   ------ 2. stupac ------------    
     Ainv[0][0]= 1;  Ainv[0][1]= 0;  Ainv[0][2]= 0;  Ainv[0][3]= 1;
     Ainv[1][0]= 0;  Ainv[1][1]= 1;  Ainv[1][2]=-1;  Ainv[1][3]= 0;
     Ainv[2][0]=-1;  Ainv[2][1]= 0;  Ainv[2][2]= 0;  Ainv[2][3]=-1;
     Ainv[3][0]= 0;  Ainv[3][1]=-1;  Ainv[3][2]= 1;  Ainv[3][3]= 0;
//  Operator RRK=M^(-1) *A
    double RRK[5][4];
     RRK[0][0]= dX;   RRK[0][1]=  0;    RRK[0][2]=  0;    RRK[0][3]= dY;
     RRK[1][0]=  0;   RRK[1][1]=-dY;    RRK[1][2]= dX;    RRK[1][3]=  0;
     RRK[2][0]=-dX;   RRK[2][1]=  0;    RRK[2][2]=  0;    RRK[2][3]=-dY;
     RRK[3][0]=  0;   RRK[3][1]= dY;    RRK[3][2]=-dX;    RRK[3][3]=  0;
//   Operator ZK=A^(-1) * Z^(-1) * A 
     ZK[0][0]=dX;    ZK[0][1]=dY;
     ZK[1][0]=dY;    ZK[1][1]=dX;
     ZK[2][0]=dX;    ZK[2][1]=dY;
     ZK[3][0]=dY;    ZK[3][1]=dX;
//   Granice ekrana u sustavu (i,j):  
     i_min=m_x*Xmin;
     i_max=m_x*Xmax;
     j_min=m_y*Ymin;
     j_max=m_y*Ymax;
     imin=static_cast<long int >(m_x*Xmin);
     imax=static_cast<long int >(m_x*Xmax);
     jmin=static_cast<long int >(m_y*Ymin);
     jmax=static_cast<long int >(m_y*Ymax);
//   Koordinate radara na slici
     i_0=m_x*X0;
     j_0=m_y*Y0;
     i0=static_cast<long int >(m_x*X0);
     j0=static_cast<long int >(m_y*Y0);
//   Granice za y po kvadrantima i x po kvadrantima, ovisno o y. 
//   Prelaz u (iIV,jIV), argumenti su dobiveni transformacijom:
//                      (i''',j''') = (i,j)*A

     int k;
     double iii1, iii2, jjj1, jjj2;
     double iiii_3, jjjj_3;
     double iiii_4, jjjj_4;


     for (k=0;k<4;k++)
     {
         //printf("k=%2d\n",k);
         iii1=((i_min-i_0)*A[k][0]+(j_min-j_0)*A[k][1]);
         jjj1=((i_min-i_0)*A[k][2]+(j_min-j_0)*A[k][3]);
         iii2=iii1+(LSx-1)*A[k][0]+(LSy-1)*A[k][1];
         jjj2=jjj1+(LSx-1)*A[k][2]+(LSy-1)*A[k][3];

         iii_max[k]=max<double>(iii1,iii2);
         jjj_max[k]=max<double>(jjj1,jjj2);

         if (active[k]=active[k] && (iii_max[k]>=0) && (jjj_max[k]>=0))
         {
             iii_min[k]=max<double>(0,min<double>(iii1,iii2));
             jjj_min[k]=max<double>(0,min<double>(jjj1,jjj2));

             iiii_3=iii_min[k]-iii1;
             jjjj_3=jjj_min[k]-jjj1;

             iiii_4=iii_max[k]-iii1;
             jjjj_4=jjj_max[k]-jjj1;

             if (iiii_3<iiii_4)
             {
             m1[k]=static_cast<long int>(ceil(iiii_3));
             m2[k]=static_cast<long int>(floor(iiii_4));
             d_m[k]= 1;
             }
             else
             {
             m1[k]=static_cast<long int>(floor(iiii_3));
             m2[k]=static_cast<long int>(ceil(iiii_4));
             d_m[k]=-1;
             }
             if (jjjj_3<jjjj_4)
             {
             n1[k]=static_cast<long int>(ceil(jjjj_3));
             n2[k]=static_cast<long int>(floor(jjjj_4));
             d_n[k]= 1;
             }
             else
             {
             n1[k]=static_cast<long int>(floor(jjjj_3));
             n2[k]=static_cast<long int>(ceil(jjjj_4));
             d_n[k]=-1;
             }

             RK[k][0]=((i_min-i_0)*RRK[k][0]+(j_min-j_0)*RRK[k][1]);
             RK[k][1]=((i_min-i_0)*RRK[k][2]+(j_min-j_0)*RRK[k][3]);
if (verbos) {

             printf("    iii_min=%8.2f iii_max=%8.2f\n",iii_min[k],iii_max[k]);
             printf("    jjj_min=%8.2f jjj_max=%8.2f\n",jjj_min[k],jjj_max[k]);

             printf("    iiii_1=%5ld jjjj_1=%5ld\n",iiii_1[k],jjjj_1[k]);
             printf("    d_iiii=%8.5f d_jjjj=%8.5f\n",d_iiii[k],d_jjjj[k]);
             printf("    RK[k][0]=%8.5f RK[k][1]=%8.5f\n",RK[k][0],RK[k][1]);
             printf("    ZK[k][0]=%8.5f ZK[k][1]=%8.5f\n",ZK[k][0],ZK[k][1]);

             printf("    m1=%5ld m2=%5ld\n",m1[k],m2[k]);
             printf("    n1=%5ld n2=%5ld\n",n1[k],n2[k]);
}
         }
         else
         if (verbos)
         printf("Nije aktivan %2d\n",k);
     }

     k=4;
     if (  active[k]=((fifth>-1) && active[fifth])  )
     {
         m1[k]=m1[fifth];
         m2[k]=m2[fifth];
         n1[k]=n1[fifth];
         n2[k]=n2[fifth];
         d_m[k]= d_m[fifth];
         d_n[k]= d_n[fifth];
         RK[k][0]=RK[fifth][0];
         RK[k][1]=RK[fifth][1];
         ZK[k][0]=ZK[fifth][0];
         ZK[k][1]=ZK[fifth][1];
         iii_max[k]=iii_max[fifth];
         jjj_max[k]=jjj_max[fifth];
         memcpy(A[k],A[fifth],4*sizeof(int));
         memcpy(Ainv[k],Ainv[fifth],4*sizeof(int));
         if (verbos) {
cout<< "k=4"<<endl;
             printf("    iii_min=%8.2f iii_max=%8.2f\n",iii_min[k],iii_max[k]);
             printf("    jjj_min=%8.2f jjj_max=%8.2f\n",jjj_min[k],jjj_max[k]);

             printf("    iiii_1=%5ld jjjj_1=%5ld\n",iiii_1[k],jjjj_1[k]);
             printf("    d_iiii=%8.5f d_jjjj=%8.5f\n",d_iiii[k],d_jjjj[k]);
             printf("    RK[k][0]=%8.5f RK[k][1]=%8.5f\n",RK[k][0],RK[k][1]);
             printf("    ZK[k][0]=%8.5f ZK[k][1]=%8.5f\n",ZK[k][0],ZK[k][1]);

             printf("    m1=%5ld m2=%5ld\n",m1[k],m2[k]);
             printf("    n1=%5ld n2=%5ld\n",n1[k],n2[k]);
         }
     }

} //Priprema()

         /*********************************************************/

{ // Prikaz()

    int verbos=0;
    int k, m, n;
    double xxx, yyy, s, ds;
    double yyy_2;
    double rr, rmin_2, rmax_2;
    int ir, iz;
    int ir1, iz1, iz2;
    int  miz1, miz2;
    double iii, jjj;
    long int iii_p, jjj_p;
    long int d_iii, d_jjj;

    long int iiii, jjjj;
    long int iiiii, jjjjj;
    int nry;

if (verbos)
{
    printf("Prikaz!\n");

    for (k=0;k<5;k++)
    {
        if (active[k])
        for (int izz=ray_inx[k].first; izz<ray_inx[k].last ;izz++)
        {
            cout<< "ray: "<< izz;
            cout<< " ray_lenght["<<izz<<"]= "<< ray_lenght[izz]<<endl;

            for (int irr=0; irr < nu_bin;irr++)
            {
//                cout<< static_cast< T >( ray[izz][irr])<<", ";
            }
            cout<<endl;

        }
    }
    cout << "Kraj popisa zraka "<<endl;
}

T MAX=0;
    // No data everywhere!
    for (iiiii=0; iiiii<LSy; iiiii++)
    for (jjjjj=0; jjjjj<LSx; jjjjj++)
{
    XYprojection[iiiii][jjjjj]= (**out).RadarDataType.NoData();
}

    for (k=0;k<5;k++)
    if (active[k])
    {
        if (verbos)
        printf("k=%2d\n",k);

        nry=nry_k[k];
        rmin_2=rmin*rmin;
        rmax_2=rmax*rmax;
if (verbos) {
cout << "n1["<<k<<"]="<<n1[k]<<endl;
cout << "ZK["<<k<<"][1]="<<ZK[k][1]<<endl;
cout << "RK["<<k<<"][1]="<<RK[k][1]<<endl;
cout << "d_m["<<k<<"]="<<d_m[k]<<endl;
}
        yyy=n1[k]*ZK[k][1]+RK[k][1];
        xxx=m1[k]*ZK[k][0]+RK[k][0];

        if (xxx<0) xxx=0;
        if (yyy<0) yyy=0;

if (verbos) {
cout << " 1. >>> yyy= "<< yyy<<endl;
cout << " 1. >>> xxx= " << xxx <<endl;
}

        iz1=0;
        if (yyy>0)
        {
            s=xxx/yyy;
        }
        else
        {
            if(xxx>0)
            {
                s=slope_k[k][nry_k[k]-1]+1;
                iz1=nry-1;
            }
            else
            {
                s=1;
            }
        }
        for(; (s>slope_k[k][iz1]) && (iz1<nry-1); iz1++);

        jjj=n1[k]+((i_min-i_0)*A[k][2]+(j_min-j_0)*A[k][3]);
        if (d_m[k]>0) d_iii=d_m[k]; else d_iii=-d_m[k];
        if (d_n[k]>0) d_jjj=d_n[k]; else d_jjj=-d_n[k];


        for (n=n1[k];jjj<=jjj_max[k];n=n+d_n[k])
        {

            if(rmax_2<(rr=xxx*xxx+yyy*yyy))

                        break;

            yyy_2=yyy*yyy;
            iii=m1[k]+((i_min-i_0)*A[k][0]+(j_min-j_0)*A[k][1]);

            for(m=m1[k];
            (rmin_2>(rr=xxx*xxx+yyy_2))&& (iii<iii_max[k]);
            m=m+d_m[k])
            {
                iii=iii+d_iii;
                xxx=xxx+d_m[k]*ZK[k][0];
            }

            ir= static_cast<int >( floor((sqrt(rr)-rmin) / dr ) );

            if( ir>=0 )
            {
                if (yyy>0)
                {
                    s=xxx/yyy;
                    ds=d_m[k]*ZK[k][0]/yyy;
                }
                else
                {
                    if(xxx>0)
                    {
                        s=slope_k[k][nry_k[k]-1]+1;
                        ds=d_m[k]*ZK[k][0];
                        iz1=nry-1;
                    }
                    else
                    {
                        s=1;
                    }
                }

                for(;(slope_k[k][iz1]<s)&& iz1<nry-1;iz1++);

                if (slope_k[k][iz1+1] > 0)
                for(;(slope_k[k][iz1]>s) && iz1>0;iz1--);

                if(iz1==0)
                for(;
                (slope_k[k][0]>s) && (iii<=iii_max[k]);
                m=m+d_m[k])
                {

                    iii=iii+d_iii;
                    s=s+ds;
                    xxx=xxx+d_m[k]*ZK[k][0];
                    if(rmax*rmax<(rr=xxx*xxx+yyy*yyy))

                            break;

                }

                ir=static_cast<int>( floor((sqrt(rr)-rmin) / dr ) );

                for (iz=iz1;
                (iz<nry) && (ir< ray_lenght[iz+ray_inx[k].first] );
                iz++)
                {
                    if ( ray_lenght[iz+ray_inx[k].first] )
                    for (;
                    ( (slope_k[k][iz+1]>s) || (slope_k[k][iz+1]< 0) )
                                       &&
                                (iii<=iii_max[k]);
                    m=m+d_m[k])
                    {
                        while  (r_2[ir+1]<=rr)
                        {
                            ir++;
                            if(ir> ray_lenght[iz+ray_inx[k].first] )
                            break;
//printf("Ptikaz():  Tu sam !!!!!!    ray_lenght=[%d]=%d ir=%d\n",iz+ray_inx[k].first,ray_lenght[iz+ray_inx[k].first],ir);
                        }
                        if(ir> ray_lenght[iz+ray_inx[k].first] )
                        break;

                        iiiii=m*Ainv[k][0]+n*Ainv[k][1];
                        jjjjj=(LSy-1)-(m*Ainv[k][2]+n*Ainv[k][3]);

if (verbos) {
cout << "m="<<m<< " n=" <<n;
cout << "  iiiii="<<iiiii << "  jjjjj="<< jjjjj;
cout << "  ir="<<ir << "  iz="<<iz;
cout << "  xxx=" <<xxx<< "  yyy="<<yyy << "  rr="<<rr;
}

                        if (  ir <  ray_first[iz+ray_inx[k].first]  )
                        {
                            XYprojection[jjjjj][iiiii]=255;
                        }
                        else
                        {
                            //XYprojection[jjjjj][iiiii]=static_cast<T>(
                            //ray[iz+ray_inx[k].first][ir]);
                            XYprojection[jjjjj][iiiii]=(
                            ray[iz+ray_inx[k].first][ir]);

if (verbos)
{
cout << "ray["<<iz+ray_inx[k].first<<"]"<<"["<<ir<<"]= ";
cout<< static_cast<T>(ray[iz+ray_inx[k].first][ir]) <<endl;
cout << " i= "<<XYprojection[jjjjj][iiiii]<<endl;
}
                        }
                        iii=iii+d_iii;
                        xxx=xxx+d_m[k]*ZK[k][0];
                        rr=xxx*xxx+yyy*yyy;
                        s=s+ds;

                    }
                }  // for (iz=iz1
            } // if( ir>=0 )

                xxx=m1[k]*ZK[k][0]+RK[k][0];
                yyy=yyy+d_n[k]*ZK[k][1];
                if (xxx<0) xxx=0;
                if (yyy<0) yyy=0;
                jjj=jjj+d_jjj;
                if (iz1>0)
                iz1--;
        } // for (n=n1[k];jjj<=jjj_max[k];n=n+d_n[k])

if (verbos)
{
cout << "nu_ray= "<<nu_ray<<endl;
cout << "nu_bin* "<<nu_bin<<endl;
cout << "ray_inx["<<k<<"].first= "<< ray_inx[k].first <<endl;
cout << "ray_inx["<<k<<"].last=  "<< ray_inx[k].last<<endl;
}

    }  //  for (k=0;k<5;k++)

       T *ptuch;
       ptuch = XY_buffer;
//cout<< "ptuch = "<<ptuch<< "  XY_buffer= "<<XY_buffer;
//cout<< "LSy ="<< LSy<< "  LSx ="<< LSx<<endl;


    (**out).PutData( XY_buffer, LSx*LSy );


if (verbos)  {
    printf("Prikaz je gotov!\n");
}


}  // Prikaz()

         /*********************************************************/

return(*out);
}
