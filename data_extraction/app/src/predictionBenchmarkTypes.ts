export interface BenchmarkSummary {
  meanRmse: number;
  meanMae: number;
  meanSpearman: number;
  topDrugCorrect: number;
  cellLineCount: number;
}

export interface DrugBenchmark {
  id: string;
  name: string;
  sampleCount: number;
  inRangeCount: number;
  ridgeRmse: number;
  ridgeMae: number;
  neuralNetRmse: number;
  neuralNetMae: number;
}

export interface CellLineResponse {
  drugId: string;
  measured: number;
  ridge: number;
  neuralNet: number;
  inTestedRange: boolean;
}

interface CellLinePrediction {
  id: string;
  name: string;
  fold: number;
  responses: CellLineResponse[];
}

export interface PredictionBenchmark {
  alignment: {tumorCount: number; cellLineCount: number; geneCount: number};
  folds: number;
  components: number;
  summary: {neuralNet: BenchmarkSummary; ridge: BenchmarkSummary};
  drugs: DrugBenchmark[];
  cellLines: CellLinePrediction[];
}
