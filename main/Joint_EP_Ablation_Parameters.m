function settings = Joint_EP_Ablation_Parameters

settings.cfg.dt = 0.02;
settings.cfg.t = 0:settings.cfg.dt:30;
settings.cfg.g = [0; 0; -9.81];
settings.cfg.mUav = 1.5059;
settings.cfg.mPayload = 0.1382;
settings.cfg.cableLength = 0.5;
settings.cfg.sensor.bearingSigma = 0.00044836740538863447;
settings.cfg.sensor.bearingBias = [0.0034186655351; 0.000653223936837; -0.000255318581495];
settings.cfg.sensor.bearingNoiseShape = eye(3);
settings.cfg.sensor.bearingCorrelation = 0.8;
settings.cfg.sensor.visualEnvelopeMinimum = 0.85;
settings.cfg.sensor.visualEnvelopeAmplitude = 0.3;
settings.cfg.sensor.uavPositionSigma = 0.004;
settings.cfg.sensor.cableSigma = 0.004;
settings.cfg.sensor.imuSigma = 0.005;
settings.cfg.sensor.thrustRelativeSigma = 0.001;
settings.cfg.sensor.attitudeSigma = 0.0013962634015954637;
settings.cfg.sensor.outlierProbability = 0.0027;
settings.cfg.sensor.outlierScale = 13;

settings.cfg.sensor.attitudeBias = zeros(3,1);
settings.cfg.sensor.uavPositionBias = zeros(3,1);
settings.cfg.sensor.imuBiasBody = zeros(3,1);
settings.cfg.sensor.thrustBias = 0;
settings.cfg.sensor.cableErrorMean = 0;

settings.fixedBias.attitudeBias = [0.05;-0.04;0.03]*pi/180;
settings.fixedBias.uavPositionBias = [0.004;-0.003;0.002];
settings.fixedBias.imuBiasBody = [-0.008;-0.01;-0.07];
settings.fixedBias.thrustBias = 0.05;
settings.fixedBias.cableErrorMean = -0.05;

settings.cfg.nominal.initialPositionSigma = 0.004;
settings.cfg.nominal.initialBearingSigma = 0.026179938779914945;
settings.cfg.nominal.uavPositionVariance = 6.1e-05;
settings.cfg.nominal.cableVariance = 6.1e-05;
settings.cfg.nominal.angularVariance = 0.00359;

settings.cfg.shf.rho = 0.9999;
settings.cfg.lengthBias_m = [0.05 0.10];
settings.cfg.initialRange = 0.5;
settings.cfg.initialRangeSigma = 0.25;
settings.cfg.initialVelocitySigma = 0.2;
settings.cfg.modelAccelerationSigma = 0.8;
settings.cfg.vb.qScale = 0.3;
settings.cfg.vb.rScale = 0.1;
settings.cfg.epsilon = 1e-12;
settings.cfg.bearingOnly.measurementMultiplier = 0.10;

settings.cfg.baseline.ekfRScale = 0.01;
settings.cfg.baseline.plkfRScale = 0.01;
settings.cfg.baseline.shfRScale = 0.01;

settings.p.predictionScale = 1;
settings.p.measurementScale = 0.11499999999999999;
settings.p.covarianceStrength = 30;
settings.p.covarianceMemory = 0.75;
settings.p.meanStrength = 0.14000000000000001;
settings.p.meanMemory = 0.75;
settings.p.iterations = 2;

settings.q = 0.29999999999999999;

settings.seeds = 30271327:30271356;

end
