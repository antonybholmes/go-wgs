package db

import (
	"database/sql"
	"fmt"
	"strings"
	"sync"

	"github.com/antonybholmes/go-dna"
	"github.com/antonybholmes/go-sys"
	"github.com/antonybholmes/go-sys/db"
	"github.com/antonybholmes/go-users"
	"github.com/antonybholmes/go-web/auth/sqlite"
	webquery "github.com/antonybholmes/go-web/query"
	"github.com/antonybholmes/go-wgs"
)

type (
	WGSDB struct {
		db   *sql.DB
		file string
	}
)

const (
	DatasetsSql = `SELECT DISTINCT
		d.id,
		d.public_id AS public_id,
		g.name AS genome,
		a.name AS assembly,
		ins.name AS institution,
		d.name,
		d.short_name,
		d.description,
		s.public_id AS sample_id,
		s.name AS sample_name,
		s.coo,
		s.lymphgen_class,
		s.paired_normal_dna
		FROM datasets d
		JOIN assemblies a ON d.assembly_id = a.id
		JOIN genomes g ON a.genome_id = g.id
		JOIN institutions ins ON d.institution_id = ins.id
		JOIN dataset_samples ds ON d.id = ds.dataset_id
		JOIN samples s ON s.id = ds.sample_id
		JOIN dataset_permissions dp ON d.id = dp.dataset_id
		JOIN permissions p ON dp.permission_id = p.id
		WHERE 
			<<PERMISSIONS>>
			AND LOWER(a.name) = :assembly
		ORDER BY
			d.name, 
			s.name`

	DatasetSamplesAndVariantsSql = `SELECT
		d.id,
		COUNT(DISTINCT sv.sample_id) AS samples,
		COUNT(DISTINCT sv.variant_id) AS variants
		FROM datasets d
		JOIN dataset_sample_variants dsv ON d.id = dsv.dataset_id
		JOIN sample_variants sv ON dsv.sample_variant_id = sv.id
		GROUP BY d.id`

	BaseSearchSamplesSql = `SELECT	
		s.id,
		g.name AS genome,
		a.name AS assembly,
		d.name as dataset_name,
		s.name as sample_name,
		FROM samples s
		JOIN datasets d ON s.dataset_id = d.id
		JOIN assemblies a ON d.assembly_id = a.id
		JOIN genomes g ON a.genome_id = g.id
		JOIN dataset_permissions dp ON s.dataset_id = dp.dataset_id
		JOIN permissions p ON dp.permission_id = p.id
		WHERE 
			<<PERMISSIONS>>
			AND LOWER(a.name) = :assembly`

	AllSamplesSql = BaseSearchSamplesSql +
		` ORDER BY
			d.name, 
			s.name`

	SearchSamplesSql = BaseSearchSamplesSql +
		` AND (s.id = :id OR d.id = :id OR d.name LIKE :q OR s.name LIKE :q)
		ORDER BY
			d.name, 
			s.name`

	// SampleMetadataSql = `SELECT
	// 	md.name,
	// 	sm.value
	// 	FROM sample_metadata sm
	// 	JOIN metadata md ON md.id = sm.metadata_id
	// 	WHERE sm.sample_id = :sample_id
	// 	ORDER BY md.name`

	// order by vt.id so that dels are first, then snvs, then ins so that they will be plotted in that order
	FindVariantsSql = `
		SELECT DISTINCT
			v.id as variant_id,
			c.name AS chr,
			v.start, 
			v.end,
			v.ref, 
			v.tum,
			v.hgvs_c,
			v.hgvs_p,
			v.consequence,
			v.exon,
			vt.name AS variant_type,
			g.gene_symbol AS gene_symbol,
			t.name AS transcript,
			t.exons,
			d.public_id AS dataset,
			s.public_id AS sample,
			sv.n_depth - sv.n_alt_count AS n_ref_count, 
			sv.n_alt_count, 
			sv.n_depth,
			sv.t_depth - sv.t_alt_count AS t_ref_count, 
			sv.t_alt_count, 
			sv.t_depth,
			ROUND(sv.vaf, 4) AS vaf
		FROM variants v
		JOIN chromosomes c ON c.id = v.chr_id
		JOIN variant_types vt ON vt.id = v.variant_type_id
		JOIN genes g ON v.gene_id = g.id
		JOIN transcripts t ON v.transcript_id = t.id
		JOIN sample_variants sv ON sv.variant_id = v.id
		JOIN samples s ON sv.sample_id = s.id
		JOIN dataset_sample_variants dsv ON dsv.sample_variant_id = sv.id
		JOIN datasets d ON dsv.dataset_id = d.id
		JOIN dataset_permissions dp ON d.id = dp.dataset_id
		JOIN permissions p ON dp.permission_id = p.id
		WHERE
			<<PERMISSIONS>>
			AND <<DATASETS>>
			AND c.name = :chr AND v.end >= :start AND v.start <= :end
		ORDER BY vt.id, v.start, v.id, s.id, d.id
		LIMIT :limit
	`

	// simpler for counting mutations at each position for maf output
	// since we don't need all the details just the position and count
	MAFSql = `
		SELECT DISTINCT
			sv.sample_id AS sample_id,
			sv.variant_id AS variant_id,
			v.start, 
			v.end
		FROM variants v
		JOIN chromosomes c ON c.id = v.chr_id
		JOIN sample_variants sv ON sv.variant_id = v.id
		JOIN samples s ON sv.sample_id = s.id
		JOIN dataset_sample_variants dsv ON dsv.sample_variant_id = sv.id
		JOIN datasets d ON dsv.dataset_id = d.id
		JOIN dataset_permissions dp ON d.id = dp.dataset_id
		JOIN permissions p ON dp.permission_id = p.id
		WHERE
			<<PERMISSIONS>>
			AND <<DATASETS>>
			AND c.name = :chr AND v.end >= :start AND v.start <= :end
		ORDER BY v.start
		LIMIT :limit
	`

	SampleCountSql = `
		SELECT COUNT(DISTINCT s.id)
		FROM samples s
		JOIN dataset_samples ds ON s.id = ds.sample_id
		JOIN datasets d ON ds.dataset_id = d.id
		JOIN dataset_permissions dp ON d.id = dp.dataset_id
		JOIN permissions p ON dp.permission_id = p.id
		WHERE
			<<PERMISSIONS>>
			AND <<DATASETS>>
	`

	// FindSampleDatasetsSql = `
	// 	SELECT DISTINCT
	// 		d.name
	// 	FROM samples s
	// 	JOIN dataset_samples ds ON s.id = ds.sample_id
	// 	JOIN datasets d ON ds.dataset_id = d.id
	// 	WHERE
	// 		s.id = :sample
	//`
)

var (
	instance *WGSDB
	once     sync.Once
)

func Init(file string) {
	once.Do(func() {
		instance = NewWGSDB(file)
	})

}

func NewWGSDB(file string) *WGSDB {

	db := sys.Must(sql.Open(db.Sqlite3DB, file+db.SqliteDSN))

	return &WGSDB{file: file, db: db}
}

// func (mdb *WGSDB) Dir() string {
// 	return mdb.dir
// }

func Datasets(assembly string, isAdmin bool, permissions []string) ([]*wgs.Dataset, error) {
	// determine size of all datasets

	rows, err := instance.db.Query(DatasetSamplesAndVariantsSql)

	if err != nil {
		return nil, err //fmt.Errorf("there was an error with the database query")
	}

	defer rows.Close()

	// here we get stats for all datasets for speed since we don't
	// want to do separate queries and we also don't want to do
	// the more complex query with permissions since we just want the stats
	mapDatasetInfo := make(map[int]wgs.DatasetStats)

	var datasetId int
	var samples int
	var variants int

	for rows.Next() {
		err := rows.Scan(&datasetId, &samples, &variants)

		if err != nil {
			return nil, err //fmt.Errorf("there was an error with the database records")
		}

		mapDatasetInfo[datasetId] = wgs.DatasetStats{Id: datasetId, Samples: samples, Variants: variants}
	}

	assembly, err = webquery.ValidateLowerCaseValue(assembly)
	if err != nil {
		return nil, err
	}

	// here only datasets with permissions are collated
	namedArgs := []any{sql.Named("assembly", assembly)}

	query, err := sqlite.MakePermissionsSql(DatasetsSql, isAdmin, permissions, &namedArgs)
	if err != nil {
		return nil, err
	}

	rows, err = instance.db.Query(query, namedArgs...)

	if err != nil {
		return nil, err //fmt.Errorf("there was an error with the database query")
	}

	defer rows.Close()

	ret := make([]*wgs.Dataset, 0, 10)

	var currentDataset *wgs.Dataset = nil
	var currentSample *wgs.Sample = nil

	for rows.Next() {
		var dataset wgs.Dataset
		var sample wgs.Sample

		err := rows.Scan(&dataset.Id,
			&dataset.PublicId,
			&dataset.Genome,
			&dataset.Assembly,
			&dataset.Institution,
			&dataset.Name,
			&dataset.ShortName,
			&dataset.Description,
			&sample.PublicId,
			&sample.Name,
			&sample.COO,
			&sample.LymphgenClass,
			&sample.PairedNormalDna,
		)

		if err != nil {
			return nil, err //fmt.Errorf("there was an error with the database records")
		}

		// add the variant count if it exists
		if info, ok := mapDatasetInfo[dataset.Id]; ok {
			dataset.Variants = info.Variants
		}

		if currentDataset == nil || currentDataset.PublicId != dataset.PublicId {
			// if a new dataset, add to the list
			currentDataset = &dataset
			currentDataset.Samples = make([]*wgs.Sample, 0, 100)
			ret = append(ret, currentDataset)
		}

		if currentSample == nil || currentSample.PublicId != sample.PublicId {
			sample.Dataset = dataset.PublicId

			// new sample, init metadata map
			//sample.Metadata = make(map[string]string)
			currentSample = &sample
			currentDataset.Samples = append(currentDataset.Samples, currentSample)
			//currentDataset.Samples = append(currentDataset.Samples, &sample)
		}
	}

	return ret, nil
}

func Search(assembly string,
	location *dna.Location,
	datasetIds []string,
	isAdmin bool,
	permissions []string) ([]*wgs.Variant, error) {

	namedArgs := []any{
		sql.Named("chr", location.Chr()),
		sql.Named("start", location.Start()),
		sql.Named("end", location.End()),
		sql.Named("limit", wgs.MaxVariants)}

	query, err := sqlite.MakePermissionsSql(FindVariantsSql, isAdmin, permissions, &namedArgs)
	if err != nil {
		return nil, err
	}

	query = MakeInDatasetsSql(query, datasetIds, &namedArgs)

	rows, err := instance.db.Query(query, namedArgs...)

	//log.Debug().Msgf("querying mutations db with %v %s", isAdmin, query)

	if err != nil {
		//log.Debug().Msgf("error querying mutations db: %s", err)
		return nil, err
	}

	defer rows.Close()

	results := make([]*wgs.Variant, 0, 100)

	//var currentDatasetResults *DatasetResults

	//v.id as variant_id,
	// c.name AS chr,
	// v.start,
	// v.end,
	// v.ref,
	// v.tum,
	// v.hgvs_c,
	// v.hgvs_p,
	// v.consequence,
	// vt.name AS variant_type,
	// COALESCE(g.gene_symbol, '') AS gene_symbol,
	// d.id AS dataset_id,
	// d.name AS dataset,
	// s.id as sample_id,
	// s.name AS sample,
	// sv.t_depth - sv.t_alt_count AS ref_count,
	// sv.t_alt_count,
	// sv.t_depth,
	// sv.vaf

	var currentVariant *wgs.Variant = nil

	var dataset string

	for rows.Next() {
		var variant wgs.Variant

		err := rows.Scan(
			&variant.Id,
			&variant.Chr,
			&variant.Start,
			&variant.End,
			&variant.Ref,
			&variant.Tum,
			&variant.HGVSc,
			&variant.HGVSp,
			&variant.Consequence,
			&variant.Exon,
			&variant.Type,
			&variant.Gene,
			&variant.Transcript,
			&variant.Exons,
			&dataset,
			&variant.Sample,
			&variant.NRefCount,
			&variant.NAltCount,
			&variant.NDepth,
			&variant.TRefCount,
			&variant.TAltCount,
			&variant.TDepth,
			&variant.Vaf,
		)

		//log.Debug().Msgf("found mutation %v", mutation)

		if err != nil {
			return nil, err
		}

		// if there are multiple datasets for the same variant, they will be grouped together
		// by keeping the first variant and adding datasets to it as they come in since ordered by dataset
		// if the variant changes then it must be a new entry however if the variant id stays the same but
		// sample changes then it is also a new entry since same variant can be in multiple samples but
		// we want to keep them separate for plotting purposes.
		if currentVariant == nil || variant.Id != currentVariant.Id || variant.Sample != currentVariant.Sample {
			currentVariant = &variant
			currentVariant.Datasets = make([]string, 0, 5)
			results = append(results, currentVariant)
		}

		// if same variant, just add dataset to list
		currentVariant.Datasets = append(currentVariant.Datasets, dataset)

		// since ordered by dataset we can group here
		// if currentDatasetResults == nil || currentDatasetResults.Dataset != variant.Dataset {
		// 	// create a new stores for this dataset and set to current
		// 	currentDatasetResults = &DatasetResults{Dataset: variant.Dataset, Variants: make([]*Variant, 0, 100)}
		// 	results.DatasetResults = append(results.DatasetResults, currentDatasetResults)
		// }

	}

	if err := rows.Err(); err != nil {
		return nil, err
	}

	return results, nil
}

// MAF returns the minor allele frequency at a location for a set of datasets by counting the number of samples with a mutation at
// each position and dividing by the total number of alleles in those samples (2 per sample for diploid).
// This returns the counts and alleles assuming consumer will translate to MAF as needed.
func MAF(assembly string,
	location *dna.Location,
	datasetIds []string,
	isAdmin bool,
	user *users.AuthUserJWTClaims) (*wgs.MAFResults, error) {

	namedArgs := []any{}

	query, err := sqlite.MakePermissionsSql(SampleCountSql, isAdmin, user.Permissions, &namedArgs)
	if err != nil {
		return nil, err
	}

	query = MakeInDatasetsSql(query, datasetIds, &namedArgs)

	var samples int
	err = instance.db.QueryRow(query, namedArgs...).Scan(&samples)
	if err != nil {
		return nil, err
	}

	namedArgs = []any{
		sql.Named("chr", location.Chr()),
		sql.Named("start", location.Start()),
		sql.Named("end", location.End()),
		sql.Named("limit", wgs.MaxVariants)}

	query, err = sqlite.MakePermissionsSql(MAFSql, isAdmin, user.Permissions, &namedArgs)
	if err != nil {
		return nil, err
	}

	query = MakeInDatasetsSql(query, datasetIds, &namedArgs)

	rows, err := instance.db.Query(query, namedArgs...)

	if err != nil {
		return nil, err
	}

	defer rows.Close()

	var variantId int
	var sampleId int
	var start int
	var end int

	mafMap := make(map[int]*wgs.MAFLocation)
	mafs := make([]*wgs.MAFLocation, 0, 200)

	for rows.Next() {

		err := rows.Scan(
			&sampleId,
			&variantId,
			&start,
			&end,
		)

		//log.Debug().Msgf("found mutation %v", mutation)

		if err != nil {
			return nil, err
		}

		// if there are multiple datasets for the same variant, they will be grouped together
		// by keeping the first variant and adding datasets to it as they come in since ordered by dataset
		// if the variant changes then it must be a new entry however if the variant id stays the same but
		// sample changes then it is also a new entry since same variant can be in multiple samples but
		// we want to keep them separate for plotting purposes.

		for pos := start; pos <= end; pos++ {
			maf, ok := mafMap[pos]

			// for each position in the variant, add to maf map if not there and then increment count for maf at that position
			if !ok {
				maf = &wgs.MAFLocation{Start: pos, Index: pos - location.Start() + 1, Count: 0}
				mafMap[pos] = maf
				mafs = append(mafs, maf)
			}

			maf.Count += 1
		}

	}

	if err := rows.Err(); err != nil {
		return nil, err
	}

	results := wgs.MAFResults{Location: location, Datasets: datasetIds, Samples: samples, Alleles: 2 * samples, MAFs: mafs}

	return &results, nil
}

// func (wdb *WGSDB) getDatasetsForSample(sample string) ([]string, error) {

// 	namedArgs := []any{
// 		sql.Named("sample", sample)}

// 	rows, err := wdb.db.Query(FindSampleDatasetsSql, namedArgs...)

// 	if err != nil {
// 		return nil, err
// 	}

// 	defer rows.Close()

// 	results := make([]string, 0, 5)

// 	var dataset string

// 	for rows.Next() {

// 		err := rows.Scan(&dataset)

// 		if err != nil {
// 			return nil, err
// 		}

// 		results = append(results, dataset)
// 	}

// 	return results, nil
// }

func MakeInDatasetsSql(query string, datasetIds []string, namedArgs *[]any) string {
	inPlaceholders := make([]string, len(datasetIds))

	for i, datasetId := range datasetIds {
		ph := fmt.Sprintf("did%d", i+1)
		inPlaceholders[i] = ":" + ph
		*namedArgs = append(*namedArgs, sql.Named(ph, datasetId))
	}

	return strings.Replace(query, "<<DATASETS>>", "d.public_id IN ("+strings.Join(inPlaceholders, ",")+")", 1)
}
