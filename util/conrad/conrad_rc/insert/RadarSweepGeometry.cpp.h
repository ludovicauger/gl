//***************************************************************************//
//    ***
//    *** class clssRadarSweepGeometry  *** //
//    ***
//---------------------------------------------------------------------------//
clssRadarSweepGeometry::clssRadarSweepGeometry()
{
    Initialize( );
}
//---------------------------------------------------------------------------//
clssRadarSweepGeometry::~clssRadarSweepGeometry()
{
    Clean( );
}
//---------------------------------------------------------------------------//
void clssRadarSweepGeometry::Initialize( int i)
{
    n_point[i]=numeric_limits<int>::signaling_NaN( );
    equidist[i]= isOK[i]= false;
    qmin[i]= qmax[i]=dq[i]=numeric_limits<double>::signaling_NaN( );
    q[i]= qdiff[i] = NULL;
    if (i == SecondCoordinate[s_ty] )
    {
        q_f = q_l =  NULL;
        indx_f = length = NULL;
    }

}
//---------------------------------------------------------------------------//
void clssRadarSweepGeometry::Initialize( )
{
    s_ty=NONE;
    for (int i=0; i < 3; i++ )
    Initialize( i);
}
//---------------------------------------------------------------------------//
void clssRadarSweepGeometry::Clean( int i)
{
    if ( q[i] )
    free ( q[i] );
    if ( qdiff[i]  ) 
    free ( qdiff[i]  ); 
    if (i == SecondCoordinate[s_ty] )
    {
        if (q_f )
        free(q_f);
        if ( q_l )
        free(q_l );
        if ( indx_f )
        free(indx_f );
        if ( length )
        free(length );
    }
    Initialize( i );
}
//---------------------------------------------------------------------------//
void clssRadarSweepGeometry::Clean()
{
    for (int i=0; i < 3; i++ )
    Clean( i );

}
//---------------------------------------------------------------------------//
void clssRadarSweepGeometry::swt(RadarSweep_t sty)
{
    s_ty = sty;
    fixed = FixedCoordinate[s_ty];
}
//---------------------------------------------------------------------------//
void clssRadarSweepGeometry::SecondAxis(int i)
{
    int k = FirstCoordinate[s_ty];
    int j;
    q_f= (double *)calloc(n_point[k]+1 ,sizeof(double) );
    indx_f= (int *)calloc(n_point[k]+1 ,sizeof(int) );
    q_l= (double *)calloc(n_point[k]+1 ,sizeof(double) );
    length= (int *)calloc(n_point[k]+1 ,sizeof(int) );
    for ( j=0; j< n_point[k]; j++ )
    {
         q_f[j]    = qmin[i];
         indx_f[j] = 0;
         q_l[j]    = qmax[i];
         length[j] = n_point[i];
     } 
     q_f[j]    = q_f[0];
     indx_f[j] = indx_f[0];
     q_l[j]    = q_l[0];
     length[j] = length[0];
}
//---------------------------------------------------------------------------//
void clssRadarSweepGeometry::
Q(const Coordinate_t c, double q_min, double q_max, double d_q,int npoint)
{
    
    if ( s_ty==NONE )
    return;
    

    int i;
    for (i = 0; i < 3; i++)
    {
        if ( c == CoordSystem[s_ty][i] ) 
        {
            if ( i == fixed)
            {
                Q( c, q_min );
            }
            else
            {
                Clean( i );
                equidist[i]= true;
                isOK[i]    = true;
                n_point[i] = npoint;
                qmin[i]    = q_min;
                qmax[i]    = q_max;
                dq[i]      = d_q;
                q[i]   = (double*) calloc( n_point[i]+1, sizeof(double) );
                qdiff[i]= (double*) calloc( n_point[i], sizeof(double) );
                q[i][0] = qmin[i];
                for (int j = 0; j <  n_point[i]; j++ )
                {
                    qdiff[i][j] = dq[i];
                    q[i][j+1] = q[i][j]+ dq[i];
                }

                q[i][npoint] = q[i][npoint - 1] + dq[i];

                if (i == SecondCoordinate[s_ty] )
                SecondAxis(i);
                
            }

            break;
        }
    }
}
//---------------------------------------------------------------------------//
void clssRadarSweepGeometry::Q(Coordinate_t c, double q_in)
{
    
    if ( s_ty==NONE )
    return;

    int i;
    for (i = 0; i < 3; i++)
    {
        
        if ( c == CoordSystem[s_ty][i] ) 
        if ( i == fixed)
        {
            Clean( i );
            equidist[i]= true;
            isOK[i]    = true;
    
            n_point[fixed] = 1;
            qmin[fixed]    = q_in;
            qmax[fixed]    = q_in;
            dq[fixed]      = 0;
            q[i]   = (double*) calloc( 1, sizeof(double) );
            qdiff[i]= (double*) calloc( 1, sizeof(double) );
            q[i][0] = qmin[i];
        }
    }
}
//---------------------------------------------------------------------------//
void clssRadarSweepGeometry::Q(Coordinate_t c, double *q_in, int npoint)
{
    
    if ( s_ty==NONE )
    return;
    
    int i;
    for (i = 0; i < 3; i++)
    {
        if ( c == CoordSystem[s_ty][i] ) 
        {
            Clean( i );
            n_point[i] = npoint;
            equidist[i]= false;
            isOK[i]    = true;
            if ( i == fixed)
            {
                n_point[i] = 1;
                qmin[i]    = q_in[0];
                qmax[i]    = q_in[0];
                dq[i]      = 0;
            }
            else
            {
                q[i]       = (double*) calloc( npoint + 1, sizeof(double) );
                memcpy( q[i], q_in, (npoint) * sizeof(double));
                qmin[i]    = q[i][0];
                qmax[i]    = q[i][npoint-1];
                qdiff[i]   = (double*) calloc( npoint, sizeof(double) );
                double dqmin = 1000; // km
                for (int j = 0; j <  npoint; j++ )
                {
                    qdiff[i][j]   = q[i][j+1] - q[i][j];
                    if ( qdiff[i][j] < dqmin )
                    dqmin = qdiff[i][j];
                }
                dq[i] = dqmin;
                q[i][npoint] = q[i][npoint - 1] + dqmin;

                if (i == SecondCoordinate[s_ty] )
                SecondAxis( i );
            }
        }
    }
}
//---------------------------------------------------------------------------//
void clssRadarSweepGeometry::
Q(Coordinate_t c1,double q1min, double q1max, double dq1,int n_point1,
  Coordinate_t c2, double q2min, double q2max, double dq2,int n_point2,
  Coordinate_t c3, double q3)
{
    
    if ( s_ty==NONE )
    return;
    
    Q( c1 , q1min, q1max, dq1, n_point1);
    Q( c2 , q2min, q2max, dq2, n_point2);
    Q( c3 , q3);
    
}
//---------------------------------------------------------------------------//
void clssRadarSweepGeometry::
Q(RadarSweep_t s_ty,
  Coordinate_t c1,double q1min, double q1max, double dq1,int n_point1,
  Coordinate_t c2, double q2min, double q2max, double dq2,int n_point2,
  Coordinate_t c3, double q3)
{
    
    swt(s_ty);
    Q( c1 , q1min, q1max, dq1, n_point1);
    Q( c2 , q2min, q2max, dq2, n_point2);
    Q( c3 , q3);
    
}
//---------------------------------------------------------------------------//
void clssRadarSweepGeometry::
Q(double q1min, double q1max, double dq1,int n_point1,
  double q2min, double q2max, double dq2,int n_point2,
  double q3 )
{
    
    if ( s_ty==NONE )
    return;
    
    Q( CoordSystem[s_ty][FirstCoordinate[s_ty]], q1min, q1max, dq1, n_point1);
    Q( CoordSystem[s_ty][SecondCoordinate[s_ty]], q2min, q2max, dq2, n_point2);
    Q( CoordSystem[s_ty][FixedCoordinate[s_ty]], q3);
    
}
//---------------------------------------------------------------------------//
void clssRadarSweepGeometry::
Q(RadarSweep_t s_ty,
  double q1min, double q1max, double dq1,int n_point1,
  double q2min, double q2max, double dq2,int n_point2,
  double q3 )
{
    swt(s_ty);
    Q( CoordSystem[s_ty][FirstCoordinate[s_ty]], q1min, q1max, dq1, n_point1);
    Q( CoordSystem[s_ty][SecondCoordinate[s_ty]], q2min, q2max, dq2, n_point2);
    Q( CoordSystem[s_ty][FixedCoordinate[s_ty]], q3);
    
}
//---------------------------------------------------------------------------//
void clssRadarSweepGeometry::
Q( double *q1, int n_point1,
   double *q2, int n_point2,
   double  q3)
{
    
    if ( s_ty==NONE )
    return;
    
    Q( CoordSystem[s_ty][FirstCoordinate[s_ty]], q1, n_point1);
    Q( CoordSystem[s_ty][SecondCoordinate[s_ty]], q2, n_point2);
    Q( CoordSystem[s_ty][FixedCoordinate[s_ty]], q3, q3, 0, 1);
}
//---------------------------------------------------------------------------//
void clssRadarSweepGeometry::SecQEnds( double *qf,   int *n )
{
    int i = FirstCoordinate[s_ty]; 
    int k = SecondCoordinate[s_ty];
    if ( isOK[i] && isOK[k] ) 
    {
       if (q_f != NULL )
       free(q_f);
       q_f= (double *)calloc(n_point[i]+1 ,sizeof(double) );
       memcpy( q_f, qf, n_point[i] * sizeof(double));

       if (length != NULL )
       free(length);
       length= (int*)calloc(n_point[i]+1 ,sizeof(int) );
       memcpy( length, n, n_point[i] * sizeof(int));

       if (q_l != NULL )
       free(q_l);
       q_l= (double *)calloc(n_point[i]+1 ,sizeof(double) );

       if (indx_f != NULL )
       free(indx_f);
       indx_f= (int*)calloc(n_point[i]+1 ,sizeof(int) );

       if ( equidist[k] )
       {
           for (int j=0; j < n_point[i]; j++)
           {
               indx_f[j]=static_cast<int>( floor((q_f[j]-qmin[i])/dq[k]) );
	       q_l[j]  = q_f[j] + ( length[j] - 1 ) * dq[k];
           }
       }
       else
       {
           for (int j=0; j < n_point[i]; j++)
           {
               indx_f[j]= -1;
               int l;
               for ( l=0; l < n_point[k]; l++);
               if ( q[k][l] > q_f[k] ) 
               {
                   indx_f[j]= l-1;
                   break;
               }
               if ( indx_f[j] > -1 )
	       q_l[j]  = q[k][ indx_f[j] + length[j] -1];
           }
           
       }
       q_f[n_point[i]]=q_f[0];
       q_l[n_point[i]]=q_l[0];
       indx_f[n_point[i]]=indx_f[0];
       length[n_point[i]]=length[0];
    }
}
//---------------------------------------------------------------------------//
void clssRadarSweepGeometry::SecQEnds( int*ifi, int *n )
{
    int i = FirstCoordinate[s_ty]; 
    int k = SecondCoordinate[s_ty];
    if ( isOK[i] && isOK[k] ) 
    {
       if (indx_f != NULL )
       free(indx_f);
       indx_f= (int*)calloc(n_point[i]+1 ,sizeof(int) );
       memcpy( indx_f, ifi, n_point[i] * sizeof(int) );

       if (length != NULL )
       free(length);
       length= (int*)calloc(n_point[i]+1 ,sizeof(int) );
       memcpy( length, n, n_point[i] * sizeof(int));

       indx_f[n_point[i]]=indx_f[0];
       length[n_point[i]]=length[0];
    }
}
//---------------------------------------------------------------------------//
RadarSweep_t clssRadarSweepGeometry::swt()
{
    return(s_ty);
}
//---------------------------------------------------------------------------//
double clssRadarSweepGeometry::Qmin(Coordinate_t c)
{
    int i;
    for (i = 0; i < 3; i++)
    {
        if ( c == CoordSystem[s_ty][i] ) 
        {
            if ( isOK[i] ) 
            {
                return(qmin[i]);
            }
            else
            {
                cout << "WARNING: ";
                cout<< Coordinate3dName[s_ty][i];
                cout << "; min. val. is not assigned!" << endl;
                
                return (numeric_limits<double>::signaling_NaN( ));
            }
        }
    }
}
//---------------------------------------------------------------------------//
double clssRadarSweepGeometry::Qmax(Coordinate_t c)
{    
    int i;
    for (i = 0; i < 3; i++)
    {
        if ( c == CoordSystem[s_ty][i] ) 
        {
            if ( isOK[i] ) 
            {
                return(qmax[i]);
            }
            else
            {
                cout << "WARNING: ";
                cout<< Coordinate3dName[s_ty][i];
                cout << " max. val is not assigned!" << endl;
                
                return (numeric_limits<double>::signaling_NaN( ));
            }
        }
    }
}
//---------------------------------------------------------------------------//
double clssRadarSweepGeometry::Qstep(Coordinate_t c)
{
    int i;
    for (i = 0; i < 3; i++)
    {
        if ( c == CoordSystem[s_ty][i] ) 
        {
            if ( isOK[i] ) 
            {
                return(dq[i]);
            }
            else
            {
                cout << "WARNING: ";
                cout<< Coordinate3dName[s_ty][i];
                cout << " max. val is not assigned!" << endl;
                
                return (numeric_limits<double>::signaling_NaN( ));
            }
        }
    }
}
//---------------------------------------------------------------------------//
int    clssRadarSweepGeometry::Qn_point(Coordinate_t c)
{
    int i;
    for (i = 0; i < 3; i++)
    {
        if ( c == CoordSystem[s_ty][i] ) 
        {
            if ( isOK[i] ) 
            {
                return(n_point[i]);
            }
            else
            {
                cout << "WARNING: ";
                cout<< Coordinate3dName[s_ty][i];
                cout << " max. val is not assigned!" << endl;
                
                return (numeric_limits<double>::signaling_NaN( ));
            }
        }
    }
}
//---------------------------------------------------------------------------//
double * clssRadarSweepGeometry::Qpoints(Coordinate_t c)
{
    int i;
    for (i = 0; i < 3; i++)
    {
        if ( c == CoordSystem[s_ty][i] ) 
        {
            if ( isOK[i] )
            {
                return( q[i] );
            }
            return( NULL );
        }
    }
    return( NULL );
}
//---------------------------------------------------------------------------//
double *clssRadarSweepGeometry::SecQ_begin()
{
    return( q_f );
}
//---------------------------------------------------------------------------//
int    *clssRadarSweepGeometry::SecQ_length()
{
    return( length );
}
//---------------------------------------------------------------------------//
int    *clssRadarSweepGeometry::SecQ_first()
{
    return( indx_f );
}
//---------------------------------------------------------------------------//
void clssRadarSweepGeometry::ListCoordAxes()
{
     cout << " --- Coordinate list for "<< RadarSweepName[s_ty] << endl;
     for ( int i=0; i < 3;i++ )
     cout << "    "<< Coordinate3dName[s_ty][i] << endl;
}
//---------------------------------------------------------------------------//
void clssRadarSweepGeometry::PrintPoints(Coordinate_t c)
{
    double *points;
    points = Qpoints(c);

    for (int i=0; i<3; i++)
    if ( CoordSystem[s_ty][i]==c)
    {
        cout << "--- "<<Coordinate3dName[s_ty][i]<< " --- "<<endl;
        break;
    }    

    if (CoordSystem[s_ty][fixed]==c)
    {
        for (int i=0; i < Qn_point(c); i++)
        cout << i+1 <<"  "<<points[i]<<endl;
    }
    else
    for (int i=0; i < Qn_point(c)+1; i++)
    cout << i+1 <<"  "<<points[i]<<endl;

}
//---------------------------------------------------------------------------//
void clssRadarSweepGeometry::Description(Coordinate_t c)
{
    int i;
    for (i = 0; i < 3; i++)
    {
        if ( c == CoordSystem[s_ty][i] ) 
        {
            cout<<  endl << "  "<< Coordinate3dName[s_ty][i]<< ": ";

            if ( isOK[i] )
            {
                if (n_point[i] > 1)
                {
                    cout << endl <<     "     n_point: "<< n_point[i] << endl;
                    if (equidist[i] )
                    {
                        cout << "    min. val: "<< qmin[i] << endl;
                        cout << "    max. val: "<< qmax[i] << endl;
                        cout << "        step: "<< dq[i] << endl;

                        cout << "    min. val: "<< Qmin(c) << endl;
                        cout << "    max. val: "<< Qmax(c) << endl;
                        cout << "        step: "<< Qstep(c) << endl;
                    }
                    //else 
/*
                    int j;
                    if ( (q[i]!=NULL) && (qdiff[i]!=NULL) )
                    {
                        for ( j = 0; j <  n_point[i]; j++ )
                        {
                            cout<<j<<"  "<< q[i][j]<<"  "<< qdiff[i][j]<< endl;
                        }
                        cout << j << "  "<<  q[i][j] << endl;
                    }
                    if ( i == SecondCoordinate[s_ty] )
                    {
                        int k = FirstCoordinate[s_ty]; 
                        for (j = 0; j <  n_point[k]; j++ )
                        cout <<j <<" "<<"first: "<<q_f[j]<< " last: "<<q_l[j]<<endl;
                        for (j = 0; j <  n_point[k]; j++ )
                        cout<<j<<" "<<"first index: "<<indx_f[j]<<" length: "<<length[j]<<endl;

                    }
*/
                }
                else 
                cout << qmin[i] << endl;
            }
            else
            cout << "  Error!  " << endl;
        }
        cout <<  endl;
    }
   

}
//---------------------------------------------------------------------------//
void clssRadarSweepGeometry::Description()
{
    cout <<  endl;
    cout << " --- Coordinates settngs for "<< RadarSweepName[s_ty] << endl;
    for ( int i=0; i < 3;i++ )
    {
        cout<<  endl << "  "<< Coordinate3dName[s_ty][i]<< ": ";

        if ( isOK[i] )
        {
            if (n_point[i] > 1)
            {
                cout << endl <<     "     n_point: "<< n_point[i] << endl;
                if (equidist[i] )
                {
                    cout << "    min. val: "<< qmin[i] << endl;
                    cout << "    max. val: "<< qmax[i] << endl;
                    cout << "        step: "<< dq[i] << endl;
                }
                //else 
/*
                {
                    int j;
                    for ( j = 0; j <  n_point[i]; j++ )
                    {
                        cout<< j <<"  "<<  q[i][j] <<"  "<<  qdiff[i][j]<< endl;
                    }
                    cout << j << "  "<<  q[i][j] << endl;
                    if ( i == SecondCoordinate[s_ty] )
                    {
                        int k = FirstCoordinate[s_ty]; 
                        for (j = 0; j <  n_point[k]; j++ )
                        cout <<j <<" "<<"first: "<<q_f[j]<< "last: "<<q_l[j]<<endl;
                        for (j = 0; j <  n_point[k]; j++ )
                        cout <<j <<" "<<"first index: "<<indx_f[j]<< "length: "<<length[j]<<endl;

                    }
                }
*/
            }
            else 
            cout << qmin[i] << endl;
        }
        else
        cout << "  Error!  " << endl;
    }
    cout <<  endl;
}
//---------------------------------------------------------------------------//
clssRadarSweepGeometry & clssRadarSweepGeometry::operator=(const clssRadarSweepGeometry &rhs)
{
    if ( &rhs == this ) return (*this);

    Clean();

    swt( rhs.s_ty );

    for ( int i = 0; i <3; i++)
    if (rhs.equidist[i])
    Q(CoordSystem[s_ty][i], rhs.qmin[i], rhs.qmax[i], rhs.dq[i], rhs.n_point[i]);
    else
    Q( CoordSystem[s_ty][i], rhs.q[i], rhs.n_point[i] );

    return (*this);
}


//--------------------------------------------------------------------------//

void clssRadarSweepGeometry::HeightIndex(int **jh, float *hj, float e, float rmin, float dr, float lat, int nh, float h0)
{

cout << "HeightIndex" << endl;

cout<<"e: " << e <<endl;
cout<<"rmin: " << rmin <<endl;
cout<<"dr:" <<dr  <<endl;
cout<<"lat:" << lat  <<endl;
cout<<"nh:" << nh <<endl;
cout<<"h0: " <<h0  <<endl;


// Heihgts in km!
    int j;
    float xb, yb, beta,delta, x, y, r=rmin, rr, h;
    float a1= 6384.4, a2= 6352.8, a; // km
    float pi = 3.14159265358979323;
    float acos, asin;
    float rrr;
    float sine, cose;
    sine = sin(e);
    cose = cos(e);

    lat  = pi*lat/180.0;
    acos = a1*cos(lat);
    asin = a2*sin(lat);
    acos = pow(acos,2);
    asin = pow(asin,2);
    a = sqrt((a1*a1*acos+a2*a2*asin)/(acos+asin));

    e = pi*e/180.0;
    rr = 4*a/3;
    xb = rr*sin(e);
    yb = -rr*cos(e);

cout<<"a: " << a <<endl;
cout<<"rr: " << rr <<endl;
cout<<"xb: " << xb <<endl;
cout<<"yb: " << yb <<endl;
cout<<"e: " << e <<endl;

cout<<"sin(e) " << sin(e) <<endl;
cout<<"cos(e): " << cos(e) <<endl;

for ( int i=0; i < 240; i++)
{
    r = r +dr;
    beta = r/rr;
    delta = e-beta;

    x = xb -rr*sin(delta);
   y = rr*cos(delta) +yb;    

    h = sqrt( x*x+pow( y + a + h0, 2) )  - a;
cout <<"****************************"<<endl;
cout<<"r: " << r <<endl;
//cout<<"x: " << x <<endl;
//cout<<"y: " << y <<endl;


cout<<"beta: " << 180*beta/pi <<endl;
cout<<"h: " << h <<endl;

x =xb*beta*beta/2-yb*beta;
y = xb*beta + yb*beta*beta/2;

rrr= (r*r)/(2*rr);

cout<< "razlika x:" << x -(r*r*sin(e)/(2*rr) + r*cos(e)) <<endl;
cout<< "razlika y:" << y -(r*sin(e) - r*r*cos(e)/(2*rr)) <<endl;

//x = r*r*sin(e)/(2*rr) + r*cos(e);
//y = r*sin(e) - r*r*cos(e)/(2*rr);

cout<< "razlika x:" << x -(rrr*sine + r*cos(e)) <<endl;
cout<< "razlika y:" << y -(r*sin(e) - rrr*cose) <<endl;
cout<<"rrr: " << rrr <<endl;


x = rrr*sine + r*cos(e);
y = r*sin(e) - rrr*cose;

cout<< "razlika h:" << h -(sqrt( x*x+pow( y + a + h0, 2) )  - a) <<endl;
cout<< "razlika h:" << 100*(h -(sqrt( x*x+pow( y + a + h0, 2) )  - a))/h<<"%" <<endl;

/*
cout<<"razlika sin(beta) " << yb*(sin(beta) -beta)<<endl;
cout<<"razlika cos(beta): " << yb*(cos(beta) -1) <<endl;

cout<< "razlika x:" << x -r*cos(e) <<endl;
cout<< "razlika y:" << y -r*sin(e) <<endl;
cout<< "razlika r:" << r -sqrt(x*x+y*y) <<endl;
x = r*cos(e);
y = r*sin(e);
cout<< "razlika h:" << h -(sqrt( x*x+pow( y + a + h0, 2) )  - a) <<endl;
cout<< "razlika h:" << 100*(h -(sqrt( x*x+pow( y + a + h0, 2) )  - a))/h<<"%" <<endl;

x = r*(1-cos(beta)) -yb*sin(beta) - x;
y = xb*sin(beta) + yb*(1-cos(beta)) - y;

cout<<"x: " << x <<endl;
cout<<"y: " << y <<endl;

cout<<"beta: " << beta <<endl;
cout<<"delta: " << delta <<endl;
cout<<"sin(delta ) " << sin(delta ) <<endl;


cout<<"rr*sin(delta) " << rr*sin(delta) <<endl;
cout<<"rr*cos(delta): " << rr*cos(delta) <<endl;
cout<<"h: " << h <<endl;
*/
}
cout <<"****************************"<<endl;
/*
    int i = 0;
    int j0 = 0;

    while ( h > hj[j0] )  j0++;
    
cout << i<< "  h: "<< h<<endl; 
cout << i<< " jh= "<< j0<<endl; 

    (*jh)[i++] = j0;
    

    for ( int j = j0+1; j < nh; j++ )
    {
cout << " j: "<< j<<endl;
        while ( h < hj[j] ) 
        { 
             i++;
             r= r + dr;

             beta = (pi*r/rr)/180;
             delta = e-beta;

             x = xb -rr*sin(delta);
             y = rr*cos(delta) +yb;

             h = sqrt( x*x+pow( y + a + h0, 2) )  - a;

cout << i<< "  h: "<< h<<endl; 

        }
        (*jh)[j] = i;
cout << j << " jh= "<< i <<endl; 
    }
*/
}

