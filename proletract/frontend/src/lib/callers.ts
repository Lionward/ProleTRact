/** The genotypers whose VCFs ProleTRact reads (proletract/backend/callers.py). */
export interface CallerInfo {
  name: string;
  url: string;
  reads: 'long' | 'short';
  gives: string; // what the file says about an allele
  logo?: string; // only with a licence that allows it, see public/logos/README.md
  credit?: string;
}

export const CALLERS: CallerInfo[] = [
  { name: 'TandemTwister', url: 'https://github.com/Lionward/TandemTwister', reads: 'long', gives: 'Bases, motif copies, methylation, reads and mosaic repeats', logo: '/logos/TandemTwister.svg' },
  { name: 'TRGT', url: 'https://github.com/PacificBiosciences/trgt', reads: 'long', gives: 'Bases, motif copies, methylation and reads' },
  { name: 'ATaRVa', url: 'https://github.com/SowpatiLab/ATaRVa', reads: 'long', gives: 'Bases and methylation', logo: '/logos/ATaRVa.png' },
  { name: 'LongTR', url: 'https://github.com/gymrek-lab/LongTR', reads: 'long', gives: 'Bases' },
  { name: 'STRdust', url: 'https://github.com/wdecoster/STRdust', reads: 'long', gives: 'Bases' },
  { name: 'STRkit', url: 'https://github.com/davidlougheed/strkit', reads: 'long', gives: 'Bases', logo: '/logos/STRkit.png', credit: 'Logo © David Lougheed 2022, designed by Evelyn Lougheed, CC BY-ND 4.0' },
  { name: 'TREAT', url: 'https://github.com/holstegelab/TREAT', reads: 'long', gives: 'Bases (assembly) or lengths (reads)' },
  { name: 'vamos', url: 'https://github.com/ChaissonLab/vamos', reads: 'long', gives: 'Order of the motifs' },
  { name: 'Straglr', url: 'https://github.com/BirolLab/straglr', reads: 'long', gives: 'Lengths' },
  { name: 'inquiSTR', url: 'https://github.com/wdecoster/inquiSTR', reads: 'long', gives: 'Lengths' },
  { name: 'HipSTR', url: 'https://github.com/tfwillems/HipSTR', reads: 'short', gives: 'Bases' },
  { name: 'ExpansionHunter', url: 'https://github.com/Illumina/ExpansionHunter', reads: 'short', gives: 'Copy numbers with a range, and the reads' },
  { name: 'GangSTR', url: 'https://github.com/gymreklab/GangSTR', reads: 'short', gives: 'Copy numbers with a range' },
];

/** "TandemTwister, TRGT, ... or GangSTR" */
export const callerNames = (last: 'and' | 'or'): string =>
  `${CALLERS.slice(0, -1).map(c => c.name).join(', ')} ${last} ${CALLERS[CALLERS.length - 1].name}`;
