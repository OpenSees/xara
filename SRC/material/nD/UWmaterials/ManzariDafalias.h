/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the   **
** University of California, Berkeley, is strictly prohibited.  See   **
** file 'COPYRIGHT'  in main directory for information on usage and   **
** redistribution,  and for a DISCLAIMER OF ALL WARRANTIES.           **
**                                                                    **
** Developed by:                                                      **
**   Frank McKenna (fmckenna@ce.berkeley.edu)                         **
**   Gregory L. Fenves (fenves@ce.berkeley.edu)                       **
**   Filip C. Filippou (filippou@ce.berkeley.edu)                     **
**                                                                    **
** ****************************************************************** */
                                                                       
// Written: Alborz Ghofrani, Pedro Arduino
//			May 2013, University of Washington
                                                                      
// Description: This file contains the implementation for the ManzariDafalias class.
#pragma once

#include <cassert>
#include <NDMaterial.h>
#include <Matrix.h>
#include <Vector.h>
#include <VectorND.h>
#include <MatrixND.h>
#include <Information.h>
#include <Parameter.h>

using namespace OpenSees;



class ManzariDafalias : public NDMaterial
{
public:
	  
    // full constructor
    ManzariDafalias(int tag, int classTag, 
		            double G0, 
					double nu, 
					double e_init, double Mc, double c, double lambda_c, double e0, double ksi,
					double P_atm, double m, double h0, double ch, double nb, double A0, double nd, double z_max, double cz, double mDen, 
					int integrationScheme = 1, int tangentType = 0, int JacoType = 1, double TolF = 1.0e-7, double TolR = 1.0e-7);
    // full constructor
    ManzariDafalias(int tag, double G0, double nu, double e_init, double Mc, double c, double lambda_c, double e0, double ksi,
					double P_atm, double m, double h0, double ch, double nb, double A0, double nd, double z_max, double cz, double mDen, 
					int integrationScheme = 2, int tangentType = 2, int JacoType = 1, double TolF = 1.0e-7, double TolR = 1.0e-7);
    
    //specific type null constructor
    ManzariDafalias(int classTag);
    ManzariDafalias();
    ~ManzariDafalias();
 
    NDMaterial *getCopy()=0;
    const char *getType() const =0;
    int        getOrder() const =0;
    NDMaterial *getCopy(const char *type);

    int commitState();
    int revertToLastCommit();
    int revertToStart();
	int setTrialStrain(const Vector &v) {
	  assert(false);
	  return -1;
	}


	// Recorder functions
	virtual const Vector& getStressToRecord() {return mSigma;}
	const Vector getState() const;
	const Vector getAlpha() const;
	const Vector getFabric() const;
	const Vector getAlpha_in() const;

    Response *setResponse (const char **argv, int argc, OPS_Stream &output);
    int getResponse (int responseID, Information &info);

    void Print(OPS_Stream &s, int flag);

	int setParameter(const char **argv, int argc, Parameter &param);
	int updateParameter(int responseID, Information &info);

	// send mass density to element in dynamic analysis
	double getRho() override {return massDen;}
	double getVoidRatio() const {return mVoidRatio;}
	int    getNumIterations() const {return mIter;}

	virtual const Vector& getEStrain();
	virtual const Vector& getPStrain();


protected:

	// Material constants
	double m_G0;
	double m_nu;
	double m_e_init;
	double m_Mc;
	double m_c;
	double m_lambda_c;
	double m_e0;
	double m_ksi;
	double m_P_atm;
	double m_m;
	double m_h0;
	double m_ch;
	double m_nb;
	double m_A0;
	double m_nd;
	double m_z_max;
	double m_cz;
	
	// internal variables
	Vector mEpsilon;    // strain tensor
	Vector mEpsilon_n;  // strain tensor (last committed)
	Vector mSigma;      // stress tensor
	Vector mSigma_n;    // stress tensor (last committed)
	Vector mEpsilonE;	// elastic strain tensor
	Vector mEpsilonE_n;	// elastic strain tensor (last committed)
	Vector mAlpha;		// back-stress ratio
	Vector mAlpha_n;	// back-stress ratio (last committed)
	Vector mAlpha_in;	// back-stress ratio at loading reversal
	Vector mAlpha_in_n;	// back-stress ratio at loading reversal (last committed)
	double mDGamma;		// plastic multiplier
	double mDGamma_n;	// plastic multiplier (last committed)
	Vector mFabric;		// fabric tensor
	Vector mFabric_n;	// fabric tensor (last committed)
	Matrix mCe;			// elastic tangent
	Matrix mCep;		// continuum elastoplastic tangent
	Matrix mCep_Consistent; // consistent elastoplastic tangent
	double mK;			// state dependent Bulk modulus
	double mG;			// state dependent Shear modulus
	double massDen;     // mass density for dynamic analysis
	double mVoidRatio;	// material void ratio

	double	mTolF;			// max drift from yield surface
	double	mTolR;			// tolerance for Newton iterations
	char unsigned mIter;	// number of iterations
	char unsigned mJacoType;// 0: Finite Difference Jacobian, 1: Analytical Jacobian
	char unsigned mScheme;	// 0: Forward Euler Explicit, 1: Backward Euler Implicit, 2: Backward Euler Implicit with considerations for stability, 
														// 3: FE Explicit with constrained strain increment
	char unsigned mTangType;// 0: Elastic Tangent, 1: Contiuum ElastoPlastic Tangent, 2: Consistent ElastoPlastic Tangent
	bool    mUseElasticTan;
        bool    mStressCorrectionInUse;
	double	mEPS;			// machine epsilon (for FD jacobian)
	double	m_Pmin;			// Minimum allowable mean effective stress
    double  m_Presidual;    // small residual pressure (due to cohesion)
	static char unsigned mElastFlag;	// 1: enforce elastic response

	static Vector mI1;			// 2nd Order Identity Tensor
	static Matrix mIIco;		// 4th-order identity tensor, covariant
	static Matrix mIIcon;		// 4th-order identity tensor, contravariant
	static Matrix mIImix;		// 4th-order identity tensor, mixed variant
	static Matrix mIIvol;		// 4th-order volumetric tensor, IIvol = I1 tensor I1 
	static Matrix mIIdevCon;	// 4th order deviatoric tensor, contravariant
	static Matrix mIIdevMix;	// 4th order deviatoric tensor, mixed variant
	static Matrix mIIdevCo;		// 4th order deviatoric tensor, covariant
	
	// initialize these Vector and Matrices:
	static class initTensors {
	public:
		initTensors() {
			// 2nd order identity tensor
			mI1.Zero();
			mI1(0) = 1.0;
			mI1(1) = 1.0;
			mI1(2) = 1.0;
			// 4th order mixed variant identity tensor
			mIImix.Zero();
			for (int i = 0; i<6; i++) {
				mIImix(i,i) = 1.0;
			}
			// 4th order covariant identity tensor
			mIIco = mIImix;
			mIIco(3,3) = 2.0;
			mIIco(4,4) = 2.0;
			mIIco(5,5) = 2.0;
			// 4th order contravariant identity tensor
			mIIcon = mIImix;
			mIIcon(3,3) = 0.5;
			mIIcon(4,4) = 0.5;
			mIIcon(5,5) = 0.5;
			// 4th order volumetric tensor, IIvol = I1 tensor I1
			mIIvol.Zero();
			for (int i = 0; i<3; i++) {
				mIIvol(i,0) = 1.0;
				mIIvol(i,1) = 1.0;
				mIIvol(i,2) = 1.0;
			}
			// 4th order contravariant deviatoric tensor
			mIIdevCon = mIIcon - one3*mIIvol;
			// 4th order covariant deviatoric tensor
			mIIdevCo  = mIIco  - one3*mIIvol;
			// 4th order mixed variant deviatoric tensor
			mIIdevMix = mIImix - one3*mIIvol;
		}
	} initTensorOps;

	// constant computation parameters
	static constexpr double one3 = 1.0/3.0;
	static constexpr double two3 = 2.0/3.0;
	static constexpr double small = 1e-10;
	static constexpr bool debugFlag = false;
	static const double		root23;
	static const double		maxStrainInc;
	static const char unsigned	mMaxSubStep; // Max number of substepping

	// Member Functions specific for ManzariDafalias model
	void	initialize();

	void	integrate();
	void	elastic_integrator(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
					const Vector& NextStrain, Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha,
					double& NextVoidRatio, double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) const;
	void	explicit_integrator(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
					const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
					Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
					double& NextDGamma, double& NextVoidRatio,  double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) ;
	void	MaxEnergyInc(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
					const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
					Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
					double& NextDGamma, double& NextVoidRatio,  double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) ;
	void	MaxStrainInc(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
					const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
					Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
					double& NextDGamma, double& NextVoidRatio,  double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) ;
	void	MaxStrainInc(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
					const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
					Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
					double& NextDGamma, double& NextVoidRatio, double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) const;
	void	ForwardEuler(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
					const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
					Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric, 
					double& NextDGamma, double& NextVoidRatio, double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) ;
	void	ForwardEuler(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
					const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
					Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
					double& NextDGamma, double& NextVoidRatio, double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) const;
	void	ModifiedEuler(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
					const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
					Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
					double& NextDGamma, double& NextVoidRatio,  double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) ;
	void	RungeKutta4(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
					const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
					Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
					double& NextDGamma, double& NextVoidRatio,  double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) ;
	void	RungeKutta4(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
					const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
					Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
					double& NextDGamma, double& NextVoidRatio, double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) const;
	void	RungeKutta45(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
					const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
					Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
					double& NextDGamma, double& NextVoidRatio,  double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) ;  // By J.Abell @ UANDES - After Sloan
	int		BackwardEuler_CPPM(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
					const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
					Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
					double& NextDGamma,	double& NextVoidRatio, double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent, 
					int implicitLevel = 1) ;

	double	IntersectionFactor(const Vector& CurStress, const Vector& CurStrain, const Vector& NextStrain, const Vector& CurAlpha, 
				double a0, double a1) const;
	double	IntersectionFactor_Unloading(const Vector& CurStress, const Vector& CurStrain, const Vector& NextStrain, const Vector& CurAlpha) const;
	void	Stress_Correction(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
					const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& NextStrain,
					Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
					double& NextDGamma, double& NextVoidRatio,  double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent) const;
	
	int		NewtonIter(const Vector& xo, const Vector& inVar, Vector& x, Matrix& aCepPart);
	int		NewtonIter2(const Vector& xo, const Vector& inVar, Vector& sol, Matrix& aCepPart);
	int		NewtonSol(const Vector& x, const Vector &inVar, Vector& del, Matrix& Cep) const;
	int		NewtonSol(const VectorND<19>& x, const VectorND<44>& inVar, VectorND<19>& del, MatrixND<6,6>& Cep) const;
	int		NewtonIter3(const Vector& xo, const Vector& inVar, Vector& sol, Matrix& aCepPart);
	int		NewtonSol2(const Vector& x, const Vector &inVar, Vector& res, Vector& JRes, Vector& del, Matrix& Cep) const;
	int		NewtonIter2_negP(const Vector& xo, const Vector& inVar, Vector& sol, Matrix& aCepPart);
	int		NewtonSol_negP(const Vector &xo, const Vector &inVar, Vector& del, Matrix& Cep) const;
	void  NewtonRes(Vector& result, const Vector &xo, const Vector &inVar) const;
	VectorND<19> NewtonRes(const VectorND<19>& xo, const VectorND<44>& inVar) const;
	void  NewtonRes_negP(Vector& result, const Vector &xo, const Vector &inVar) const;
	VectorND<20> NewtonRes_negP(const VectorND<20>& xo, const VectorND<44>& inVar) const;
	void	GetResidual(Vector& result, const Vector& x, const Vector& inVar) const;
	void	GetJacobian(Matrix& result, const Vector &x, const Vector &inVar) const;
	void	GetFDMJacobian(Matrix& result, const Vector &delta, const Vector &inVar) const;
	void	SetManzariComponent(Vector& result, const Vector& stress, const Vector& alpha,
				const Vector& fabric, double dGamma) const;
	VectorND<19> SetManzariComponent(const VectorND<6>& stress, const VectorND<6>& alpha,
				const VectorND<6>& fabric, double dGamma) const;
	void	SetManzariStateInVar(Vector& result, const Vector& nStrain, const Vector& cStrain, const Vector& cStress, 
				const Vector& cEStrain, const Vector& cAlpha, const Vector& cFabric,
				double cVoidRatio, double nVoidRatio, const Vector& Alpha_in) const;
	VectorND<44> SetManzariStateInVar(const VectorND<6>& nStrain, const VectorND<6>& cStrain,
				const VectorND<6>& cStress, const VectorND<6>& cEStrain, const VectorND<6>& cAlpha,
				const VectorND<6>& cFabric, double cVoidRatio, double nVoidRatio,
				const VectorND<6>& Alpha_in) const;
	double	machineEPS() const;
	// Material Specific Methods
	double	Macauley(double x) const;
	double	MacauleyIndex(double x) const;
	double	g(const double cos3theta, const double c) const;
	double	GetF(const Vector& nStress, const Vector& nAlpha) const;
	double	GetF(const VectorND<6>& nStress, const VectorND<6>& nAlpha) const;
	double	GetPSI(double e, double p) const;
	double	GetLodeAngle(const Vector& n) const;
	double	GetLodeAngle(const VectorND<6>& n) const;
	void	GetElasticModuli(const Vector& sigma, double en, double en1,
				const Vector& nEStrain, const Vector& cEStrain, double &K, 
				double &G) const;
	void	GetElasticModuli(const Vector& sigma, double en, double &K, double &G) const;
	void	GetElasticModuli(const Vector& sigma, double en, double &K, double &G, double D) const;
	void	GetElasticModuli(const VectorND<6>& sigma, double en, double en1,
				const VectorND<6>& nEStrain, const VectorND<6>& cEStrain, double &K,
				double &G) const;
	void	GetElasticModuli(const VectorND<6>& sigma, double en, double &K, double &G) const;
	void	GetElasticModuli(const VectorND<6>& sigma, double en, double &K, double &G, double D) const;
	void	GetStiffness(Matrix& result, double K, double G) const;
	MatrixND<6, 6> GetStiffness(double K, double G) const;
	void	GetCompliance(Matrix& result, double K, double G) const;
	MatrixND<6, 6> GetCompliance(double K, double G) const;
	void	GetStateDependent(const Vector &stress, const Vector &alpha, const Vector &fabric
				, const double &e, const Vector &alpha_in, Vector &n, Vector &d, Vector &b
				, double &cos3Theta, double &h, double &psi, double &alphaBtheta
				, double &alphaDtheta, double &b0, double& A, double& D, double& B
				, double& C, Vector& R) const;
	void	GetStateDependent(const VectorND<6>& stress, const VectorND<6>& alpha, const VectorND<6>& fabric,
				const double& e, const VectorND<6>& alpha_in, VectorND<6>& n, VectorND<6>& d, VectorND<6>& b,
				double& cos3Theta, double& h, double& psi, double& alphaBtheta, double& alphaDtheta,
				double& b0, double& A, double& D, double& B, double& C, VectorND<6>& R) const;
	const Matrix& GetElastoPlasticTangent(const Vector& NextStress, const double& NextDGamma, const Vector& CurStrain, const Vector& NextStrain,
				const double& G, const double& K, const double& B, const double& C,const double& D, const double& h, 
				const Vector& n, const Vector& d, const Vector& b) const;
	MatrixND<6,6> GetElastoPlasticTangent(const VectorND<6>& NextStress, double NextDGamma, const VectorND<6>& CurStrain, const VectorND<6>& NextStrain,
				double G, double K, double B, double C, double D, double h,
				const VectorND<6>& n, const VectorND<6>& d, const VectorND<6>& b) const;
	void	GetNormalToYield(Vector& result, const Vector &stress, const Vector &alpha) const;
	VectorND<6> GetNormalToYield(const VectorND<6>& stress, const VectorND<6>& alpha) const;
	int	Check(const Vector& TrialStress, const Vector& stress, const Vector& CurAlpha, const Vector& NextAlpha) const;
	int	Check(const VectorND<6>& TrialStress, const VectorND<6>& stress, const VectorND<6>& CurAlpha, const VectorND<6>& NextAlpha) const;
        int     Elastic2Plastic();

	// Symmetric Tensor Operations
	double GetTrace(const Vector& v) const;
	void GetDevPart(Vector& output, const Vector& aV) const;
	void SingleDot(Vector& output, const Vector& v1, const Vector& v2) const;
	double DoubleDot2_2_Contr(const Vector& v1, const Vector& v2) const;
	double DoubleDot2_2_Contr(const VectorND<6>& v1, const VectorND<6>& v2) const;
	double DoubleDot2_2_Cov(const Vector& v1, const Vector& v2) const;
	double DoubleDot2_2_Mixed(const Vector& v1, const Vector& v2) const;
	double GetNorm_Contr(const Vector& v) const;
	void Dyadic2_2(Matrix& output, const Vector& v1, const Vector& v2) const;
	void DoubleDot4_2(Vector& result, const Matrix& m1, const Vector& v1) const;
	void DoubleDot2_4(Vector& result, const Vector& v1, const Matrix& m1) const;
	void SingleDot2_4(Matrix& output, const Vector& v1, const Matrix& m1) const;
	void Trans_SingleDot4T_2(Matrix& output, const Matrix& m1, const Vector& v1) const;
	void ToContraviant(Vector& result, const Vector& v1) const;
	void ToCovariant(Vector& result, const Vector& v1) const;
	void ToContraviant(Matrix& result, const Matrix& m1) const;
	void ToCovariant(Matrix& result, const Matrix& m1) const;

	VectorND<6> GetDevPart(const VectorND<6>& aV) const;
	VectorND<6> SingleDot(const VectorND<6>& v1, const VectorND<6>& v2) const;
	MatrixND<6,6> Dyadic2_2(const VectorND<6>& v1, const VectorND<6>& v2) const;
	VectorND<6> DoubleDot4_2(const MatrixND<6,6>& m1, const VectorND<6>& v1) const;
	VectorND<6> DoubleDot2_4(const VectorND<6>& v1, const MatrixND<6,6>& m1) const;
	MatrixND<6,6> SingleDot2_4(const VectorND<6>& v1, const MatrixND<6,6>& m1) const;
	MatrixND<6,6> Trans_SingleDot4T_2(const MatrixND<6,6>& m1, const VectorND<6>& v1) const;
	VectorND<6> ToContraviant(const VectorND<6>& v1) const;
	VectorND<6> ToCovariant(const VectorND<6>& v1) const;
	MatrixND<6,6> ToContraviant(const MatrixND<6,6>& m1) const;
	MatrixND<6,6> ToCovariant(const MatrixND<6,6>& m1) const;

};
