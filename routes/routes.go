package routes

import (
	"errors"

	"github.com/antonybholmes/go-dna"
	"github.com/antonybholmes/go-genome"
	"github.com/antonybholmes/go-sys/log"
	"github.com/antonybholmes/go-users"
	"github.com/antonybholmes/go-users/middleware"
	"github.com/antonybholmes/go-wgs/db"

	"github.com/antonybholmes/go-web"
	"github.com/antonybholmes/go-wgs"

	"github.com/gin-gonic/gin"
)

type (
	MutationParams struct {
		Locations []*dna.Location
		Datasets  []string
	}

	ReqMutationParams struct {
		Locations []string `json:"locations"`
		Datasets  []string `json:"datasets"`
	}

	PileupResp struct {
		Location  *dna.Location    `json:"location"`
		Mutations [][]*wgs.Variant `json:"mutations"`
		Samples   int              `json:"samples"`
	}

	MafResp struct {
		Location  *dna.Location `json:"location"`
		Mutations [][]string    `json:"mutations"`
		Samples   int           `json:"samples"`
	}
)

func ParseParamsFromPost(c *gin.Context) (*MutationParams, error) {

	var locs ReqMutationParams

	if err := c.Bind(&locs); err != nil {
		return nil, err
	}

	locations, err := dna.ParseLocations(locs.Locations)
	if err != nil {
		return nil, err
	}

	return &MutationParams{locations, locs.Datasets}, nil
}

func VariantDatasetsRoute(c *gin.Context) {
	middleware.JWTUserWithPermissionsRoute(c, func(c *gin.Context, user *users.AuthUserJWTClaims, isAdmin bool) {
		assembly := c.Param("assembly")

		if assembly == "" {
			web.BadReqResp(c, errors.New("assembly is required"))
			return
		}

		assembly, err := genome.NormalizeAssembly(assembly)
		if err != nil {
			web.BadReqResp(c, err)
			return
		}

		datasets, err := db.Datasets(assembly, isAdmin, user.Permissions)

		if err != nil {
			c.Error(err)
			return
		}

		web.MakeDataResp(c, "", datasets)
	})
}

func PileupRoute(c *gin.Context) {
	searchRoute(c, "pileup")
}

func VariantsRoute(c *gin.Context) {
	searchRoute(c, "variants")
}

func searchRoute(c *gin.Context, mode string) {
	middleware.JWTUserWithPermissionsRoute(c, func(c *gin.Context, user *users.AuthUserJWTClaims, isAdmin bool) {

		log.Debug().Msgf("search route called with mode %v", c.Params)

		assembly := c.Param("assembly")

		if assembly == "" {
			web.BadReqResp(c, errors.New("assembly is required"))
			return
		}

		assembly, err := genome.NormalizeAssembly(assembly)

		if err != nil {
			web.BadReqResp(c, err)
			return
		}

		log.Debug().Msgf("assembly %s", assembly)

		params, err := ParseParamsFromPost(c)

		if err != nil {
			web.BadReqResp(c, err)
			return
		}

		location := params.Locations[0]

		variants, err := db.Search(assembly,
			location,
			params.Datasets,
			isAdmin,
			user.Permissions)

		if err != nil {
			web.InternalErrorResp(c, err)
			return
		}

		if mode == "variants" {
			results := wgs.VariantSearchResults{
				Location: location,
				Variants: variants,
				Datasets: params.Datasets,
				//DatasetResults: make([]*DatasetResults, 0, 100)
			}

			web.MakeDataResp(c, "", results)
			return
		}

		pileup, err := wgs.GetPileup(location, params.Datasets, variants)

		if err != nil {
			web.InternalErrorResp(c, err)
			return
		}

		web.MakeDataResp(c, "", pileup)
	})
}

func MAFRoute(c *gin.Context) {
	middleware.JWTUserWithPermissionsRoute(c, func(c *gin.Context, user *users.AuthUserJWTClaims, isAdmin bool) {
		assembly := c.Query("assembly")

		params, err := ParseParamsFromPost(c)

		if err != nil {
			web.BadReqResp(c, err)
			return
		}

		location := params.Locations[0]

		mafResults, err := db.MAF(assembly,
			location,
			params.Datasets,
			isAdmin,
			user)

		if err != nil {
			web.InternalErrorResp(c, err)
			return
		}

		web.MakeDataResp(c, "", mafResults)
	})
}
