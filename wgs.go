package wgs

import (
	"github.com/antonybholmes/go-dna"
)

type (
	ExpressionDataIndex struct {
		ProbeIds    []string
		EntrezIds   []string
		GeneSymbols []string
	}

	ExpressionData struct {
		Exp    [][]float64
		Header []string
		Index  ExpressionDataIndex
	}

	MutationsReq struct {
		Assembly string        `json:"assembly"`
		Location *dna.Location `json:"location"`
		Samples  []string      `json:"samples"`
	}

	SampleMetadata struct {
		Name  string `json:"name"`
		Value string `json:"value"`
	}

	Sample struct {
		PublicId        string `json:"id"`
		Name            string `json:"name"`
		Dataset         string `json:"dataset"`
		COO             string `json:"coo,omitempty"`
		LymphgenClass   string `json:"lymphgenClass,omitempty"`
		PairedNormalDna string `json:"pairedNormalDna,omitempty"`
		Type            string `json:"type,omitempty"`
	}

	DatasetStats struct {
		Id       int `json:"id"`
		Samples  int `json:"samples"`
		Variants int `json:"variants"`
	}

	Dataset struct {
		PublicId    string    `json:"id"`
		Genome      string    `json:"genome"`
		Assembly    string    `json:"assembly"`
		Institution string    `json:"institution,omitempty"`
		Name        string    `json:"name"`
		ShortName   string    `json:"shortName"`
		Description string    `json:"description"`
		File        string    `json:"-"`
		Samples     []*Sample `json:"samples"`
		Id          int       `json:"-"`
		Variants    int       `json:"variants"`
	}

	Variant struct {
		Sample      string   `json:"sample"`
		Chr         string   `json:"chr"`
		Ref         string   `json:"ref"`
		Tum         string   `json:"tum"`
		Gene        string   `json:"gene"`
		Transcript  string   `json:"transcript"`
		Type        string   `json:"type"`
		Consequence string   `json:"consequence"`
		HGVSp       string   `json:"hgvsP,omitempty"`
		HGVSc       string   `json:"hgvsC,omitempty"`
		Datasets    []string `json:"datasets"`
		Start       int      `json:"start"`
		End         int      `json:"end"`
		Exon        int      `json:"exon"`
		Exons       int      `json:"exons"`
		NRefCount   int      `json:"nRefCount"`
		NAltCount   int      `json:"nAltCount"`
		NDepth      int      `json:"nDepth"`
		TRefCount   int      `json:"tRefCount"`
		TAltCount   int      `json:"tAltCount"`
		TDepth      int      `json:"tDepth"`
		Id          int      `json:"-"`
		Vaf         float64  `json:"vaf"`
		Y           int      `json:"y,omitempty"`
	}

	DatasetResults struct {
		Dataset  string     `json:"dataset"`
		Variants []*Variant `json:"variants"`
	}

	PileupResults struct {
		Location *dna.Location     `json:"location"`
		Datasets []string          `json:"datasets"`
		Pileup   []*PileupLocation `json:"pileup"`
	}

	PileupLocation struct {
		Variants []*Variant `json:"variants"`
		Start    int        `json:"start"`
		Index    int        `json:"index"`
		// keep track of max Y at position
		Y int `json:"-"`
	}

	DatasetSearchResults struct {
		Dataset  string     `json:"dataset"`
		Variants []*Variant `json:"variants"`
	}

	VariantSearchResults struct {
		Location *dna.Location `json:"location"`
		Datasets []string      `json:"datasets"`
		Variants []*Variant    `json:"variants"`
	}

	MAFLocation struct {
		Start int `json:"start"`
		Index int `json:"index"`
		// keep track of max Y at position
		Count int `json:"count"`
	}

	MAFResults struct {
		Location *dna.Location  `json:"location"`
		Datasets []string       `json:"datasets"`
		MAFs     []*MAFLocation `json:"mafs"`
		Samples  int            `json:"samples"`
		Alleles  int            `json:"alleles"`
	}
)

const (
	MaxVariants = 1000
)

func (variant *Variant) Clone() *Variant {
	var ret Variant = Variant{
		Id:        variant.Id,
		Chr:       variant.Chr,
		Start:     variant.Start,
		End:       variant.End,
		Ref:       variant.Ref,
		Tum:       variant.Tum,
		TRefCount: variant.TRefCount,
		TAltCount: variant.TAltCount,
		Gene:      variant.Gene,
		TDepth:    variant.TDepth,
		Type:      variant.Type,
		Vaf:       variant.Vaf,
		Sample:    variant.Sample,
		Datasets:  variant.Datasets,
		Y:         variant.Y,
	}

	return &ret
}

// Converts a list of variants at a location into pileup format for plotting
func GetPileup(location *dna.Location, datasets []string, variants []*Variant) (*PileupResults, error) {
	// first lets fix deletions and insertions
	// for _, datasetResults := range search.DatasetResults {
	// 	for _, mutation := range datasetResults.Variants {
	// 		// change for sorting purposes so that ins always comes last
	// 		switch mutation.Type {
	// 		case "INS":
	// 			mutation.Type = "2:INS"
	// 			// modify the output so that is begins with a caret to indicate
	// 			// an insertion
	// 			mutation.Tum = fmt.Sprintf("^%s", mutation.Tum)
	// 		case "DEL":
	// 			mutation.Type = "3:DEL"
	// 		default:
	// 			mutation.Type = "1:SNV"
	// 		}
	// 	}
	// }

	start := location.Start()
	end := location.End()

	// put together by position, type, tum

	//yMap := make(map[int]int)
	//pileupMap := make(map[int]map[string]map[string][]*Variant)

	// init pileups
	pileups := make([]*PileupLocation, location.Len())

	for i := range location.Len() {
		pileups[i] = &PileupLocation{Start: location.Start() + i, Index: i, Variants: make([]*Variant, 0, 100)}
	}

	y := -1

	//the relative position from target start
	pos := -1
	var pileup *PileupLocation

	for _, variant := range variants {
		switch variant.Type {
		case "DEL":
			y = -1
			for i := range variant.End - variant.Start + 1 {
				p := variant.Start + i
				pos = p - start

				if p < start || p > end {
					continue
				}

				pileup = pileups[pos]

				// since we are in position order,
				// find the next height slot for this
				// entry
				if i == 0 {
					pileups[pos], y = nextYSlot(pileup)
				} else {
					// update every position of deletion to have
					// new y of start so that deletion will remain
					// on its own row with no break
					pileups[pos].Y = pileups[pos-1].Y
				}

				pileups[pos] = addToPileup(variant, y, pileup)
			}

		case "INS":
			pos = variant.Start - start
			pileup = pileups[pos]
			pileups[pos], y = nextYSlot(pileup)
			pileups[pos] = addToPileup(variant, y, pileup)
		default:
			// deal with concatenated snps e.g. ACG>TGT
			//tum := []rune(mutation.Tum)
			y = -1
			for i, c := range variant.Tum {
				// clone and change tumor
				mut2 := variant.Clone()
				mut2.Tum = string(c)
				mut2.Type = "SNV"
				p := mut2.Start + i
				pos = p - start

				if p < start || p > end {
					continue
				}

				pileup = pileups[pos]

				if i == 0 {
					pileups[pos], y = nextYSlot(pileup)
				} else {
					// update every position of deletion to have
					// new y of start so that deletion will remain
					// on its own row with no break
					pileups[pos].Y = pileups[pos-1].Y
				}

				pileups[pos] = addToPileup(mut2, y, pileup)
			}

		}

	}

	// keep only positions with something in them
	filtered := make([]*PileupLocation, 0, len(pileups))

	for _, loc := range pileups {
		if len(loc.Variants) > 0 {
			filtered = append(filtered, loc)
		}
	}

	// init pileup
	// pileup := make([][]*Variant, location.Len())

	// for i := range location.Len() {
	// 	pileup[i] = []*Variant{}
	// }

	// // get sorted start positions
	// starts := make([]int, 0, len(pileupMap))

	// for start := range pileupMap {
	// 	starts = append(starts, start)
	// }

	// slices.Sort(starts)

	// // assemble pileups on each start location
	// for _, start := range starts {
	// 	// sort variant types
	// 	variantTypes := make([]string, 0, len(pileupMap[start]))

	// 	for variantType := range pileupMap[start] {
	// 		variantTypes = append(variantTypes, variantType)
	// 	}

	// 	sort.Strings(variantTypes)

	// 	for _, variantType := range variantTypes {
	// 		// sort variant change
	// 		tumors := make([]string, 0, len(pileupMap[start][variantType]))

	// 		for tumor := range pileupMap[start][variantType] {
	// 			tumors = append(tumors, tumor)
	// 		}

	// 		sort.Strings(tumors)

	// 		for _, tumor := range tumors {
	// 			mutations := pileupMap[start][variantType][tumor]

	// 			for _, mutation := range mutations {
	// 				offset := start - location.Start()

	// 				pileup[offset] = append(pileup[offset], mutation)
	// 			}
	// 		}
	// 	}
	// }

	// // extract the datasets on which dataframe we are using

	// // for _, results := range search.DatasetResults {
	// // 	datasets.Add(results.Dataset)
	// // }

	return &PileupResults{Location: location, Datasets: datasets, Pileup: filtered}, nil
}

func nextYSlot(pileup *PileupLocation) (*PileupLocation, int) {
	y := pileup.Y
	pileup.Y += 1

	return pileup, y
}

func addToPileup(
	variant *Variant,
	y int,
	pileup *PileupLocation,
) *PileupLocation {

	variant.Y = y

	pileup.Variants = append(pileup.Variants, variant)

	// _, ok = (*pileupMap)[start]

	// if !ok {
	// 	(*pileupMap)[start] = make(map[string]map[string][]*Variant)
	// }

	// _, ok = (*pileupMap)[start][variant.Type]

	// if !ok {
	// 	(*pileupMap)[start][variant.Type] = make(map[string][]*Variant)
	// }

	// _, ok = (*pileupMap)[start][variant.Type][variant.Tum]

	// if !ok {
	// 	(*pileupMap)[start][variant.Type][variant.Tum] = make([]*Variant, 0, 100)
	// }

	// (*pileupMap)[start][variant.Type][variant.Tum] = append((*pileupMap)[start][variant.Type][variant.Tum], variant)

	return pileup
}

// func rowsToMutations(rows *sql.Rows) ([]*Mutation, error) {

// 	mutations := make([]*Mutation, 0, 100)

// 	defer rows.Close()

// 	for rows.Next() {
// 		var mutation Mutation

// 		err := rows.Scan(
// 			&mutation.Sample,
// 			&mutation.Chr,
// 			&mutation.Start,
// 			&mutation.End,
// 			&mutation.Ref,
// 			&mutation.Tum,
// 			&mutation.Alt,
// 			&mutation.Depth,
// 			&mutation.Type,
// 			&mutation.Vaf,
// 		)

// 		if err != nil {
// 			fmt.Println(err)
// 		}

// 		mutations = append(mutations, &mutation)
// 	}

// 	log.Debug().Msgf("all the muts %d", len(mutations))

// 	return mutations, nil
// }
