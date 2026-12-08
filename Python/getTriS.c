PMatrix PCyncComputeECG::getTriS( const PVector & depIn, const PVector & repIn, int maxt ) const
{
    PMatrix S( mGeom.nFaces(), maxt );
    S.fill( 1.0 );
    double *  dataS = S.data();   // Get the matrix memory
    const double * dep( depIn.data() );
    const double * rep( repIn.data() );

    for ( int iFace = 0; iFace < S.Nr(); iFace++ )
    {
        double *  rowS = &dataS [ iFace * S.Nc() ];

        const PFace &face( mGeom.face(iFace) );
        const P3DVector & v0( face.vertex0( mGeom ) );
        const P3DVector & v1( face.vertex1( mGeom ) );
        const P3DVector & v2( face.vertex2( mGeom ) );
        double triArea( face.area() );
        double tdep0    = dep[face.I0()];
        double tdep1    = dep[face.I1()];
        double tdep2    = dep[face.I2()];
        int trepstart = 0;
        double triangleFraction = 0.0;
        for ( int t = 0; t < S.Nc(); t++ )
        {
            rowS[t] = 0.0;
            if ( t >= tdep0 || t >= tdep1 || t >= tdep2 )
            {
                if ( t >= tdep0 && t >= tdep1 && t >= tdep2 )
                {
                    rowS[t] = t < tdep0 ? 0.0 :1.0;
                }
                else if ( t >= tdep0  && t < tdep1 && t < tdep2 )
                {
                    // s = 1.0 /( 1.0 +  exp(DEPSLOPE  * t-tdep0 ) );
                    P3DVector v01 = (v1-v0) * qBound(0.0, ( t - tdep0 ) / ( tdep1 - tdep0 ), 1.0);
                    P3DVector v02 = (v2-v0) * qBound(0.0, ( t - tdep0 ) / ( tdep2 - tdep0 ), 1.0);
                    triangleFraction = ( v01.cross( v02 ).length() / 2.0);
                }
                else if ( t >= tdep0  && t >= tdep1 && t < tdep2 )
                {
                    // s = 1.0 /( 1.0 +  exp(DEPSLOPE  * t-tdep0 ) );
                    P3DVector v20 = (v2-v0) * qBound(0.0, ( tdep2 - t ) / ( tdep2 - tdep0 ), 1.0);
                    P3DVector v21 = (v2-v1) * qBound(0.0, ( tdep2 - t ) / ( tdep2 - tdep1 ), 1.0);
                    triangleFraction = triArea - ( v20.cross( v21 ).length() / 2.0);
                }
                else if ( t >= tdep1 && t < tdep0 && t < tdep2 )
                {
                    // s = 1.0 /( 1.0 +  exp(DEPSLOPE  * t-tdep1 ) );
                    P3DVector v10 = (v0-v1) * qBound(0.0, ( t - tdep1 ) / ( tdep0 - tdep1 ), 1.0);
                    P3DVector v12 = (v2-v1) * qBound(0.0, ( t - tdep1 ) / ( tdep2 - tdep1 ), 1.0);
                    triangleFraction = ( v10.cross( v12 ).length() / 2.0);
                }
                else if ( t >= tdep1 && t >= tdep2 && t < tdep0 )
                {
                    // s = 1.0 /( 1.0 +  exp(DEPSLOPE  * t-tdep1 ) );
                    P3DVector v01 = (v0-v1) * qBound(0.0, ( tdep0 - t ) / ( tdep0 - tdep1 ), 1.0);
                    P3DVector v02 = (v0-v2) * qBound(0.0, ( tdep0 - t ) / ( tdep0 - tdep2 ), 1.0);
                    triangleFraction = triArea - ( v01.cross( v02 ).length() / 2.0);
                }
                else if ( t >= tdep2 && t < tdep0 && t < tdep1 )
                {
                    // s = 1.0; /( 1.0 +  exp(DEPSLOPE  * t-tdep2 ) );
                    P3DVector v20 = (v0-v2) * qBound(0.0, ( t - tdep2 ) / ( tdep0 - tdep2 ), 1.0);
                    P3DVector v21 = (v1-v2) * qBound(0.0, ( t - tdep2 ) / ( tdep1 - tdep2 ), 1.0);
                    triangleFraction = ( v20.cross( v21 ).length() / 2.0);
                }
                else if ( t >= tdep2 && t >= tdep0 && t < tdep1 )
                {
                    // s = 1.0; /( 1.0 +  exp(DEPSLOPE  * t-tdep2 ) );
                    P3DVector v10 = (v1-v0) * qBound(0.0, ( tdep1 - t ) / ( tdep1 - tdep0 ), 1.0);
                    P3DVector v12 = (v1-v2) * qBound(0.0, ( tdep1 - t ) / ( tdep1 - tdep2 ), 1.0);
                    triangleFraction = triArea - ( v10.cross( v12 ).length() / 2.0);
                }
                else
                {
                    qDebug() << "should not happen";
                }
                rowS[t] = triangleFraction / triArea;
            }
        }

        if ( !repIn.isEmpty() )
        {
            double trep0    = rep[face.I0()];
            double trep1    = rep[face.I1()];
            double trep2    = rep[face.I2()];

            for ( int t = trepstart; t < S.Nc(); t++ )
            {
                double s  = ( 1.0 / ( 1.0 + exp( mBeat.getPlateauSlope() * (t - trep0) ) ) ) * ( 1.0 / ( 1.0 + exp( mBeat.getRepSlope()     * (t - trep0) ) ) );
                s        += ( 1.0 / ( 1.0 + exp( mBeat.getPlateauSlope() * (t - trep1) ) ) ) * ( 1.0 / ( 1.0 + exp( mBeat.getRepSlope()     * (t - trep1) ) ) );
                s        += ( 1.0 / ( 1.0 + exp( mBeat.getPlateauSlope() * (t - trep2) ) ) ) * ( 1.0 / ( 1.0 + exp( mBeat.getRepSlope()     * (t - trep2) ) ) );
                rowS[t] *= (s / 3.0);
            }
        }
    }
    // S.save("Stest.s");
    return S;
}