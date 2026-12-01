# OrderedCollections is not a test dependency; reuse the one ClimaAnalysis loads.
const OrderedDict = ClimaAnalysis.Var.OrderedDict

@testset "Variable menu and transect" begin

    @testset "clean_long_name" begin
        @test ClimaViz.clean_long_name("Soil temperature, average within 1 Month") == "Soil temperature"
        @test ClimaViz.clean_long_name("Surface Temperature, min within 1 Month") == "Surface Temperature"
        @test ClimaViz.clean_long_name("Energy per unit ground area, Instantaneous") == "Energy per unit ground area"
        @test ClimaViz.clean_long_name("Air Temperature (K)") == "Air Temperature (K)"
    end

    @testset "var_label_class" begin
        @test ClimaViz.var_label_class(ClimaViz.VarInfo("tsoil", "Soil temperature", true, false)) == "climaviz-var-3d"
        @test ClimaViz.var_label_class(ClimaViz.VarInfo("gpp", "GPP", false, true)) == "climaviz-var-bench"
        @test ClimaViz.var_label_class(ClimaViz.VarInfo("ct", "Canopy T", false, false)) == "climaviz-var-plain"
    end

    @testset "haversine_km" begin
        @test ClimaViz.haversine_km(0.0, 0.0, 0.0, 0.0) == 0.0
        # One degree of latitude ≈ 111.2 km
        @test isapprox(ClimaViz.haversine_km(0.0, 0.0, 0.0, 1.0), 111.19; atol = 0.1)
    end

    @testset "transect_points" begin
        lon_grid = collect(-179.5:1.0:179.5)
        lat_grid = collect(-89.5:1.0:89.5)
        lons, lats, dist = ClimaViz.transect_points(0.0, 0.0, 10.0, 0.0, lon_grid, lat_grid)
        @test first(lons) == 0.0 && last(lons) == 10.0
        @test all(==(0.0), lats)
        @test length(lons) == 21  # ~2 samples per grid cell
        @test issorted(dist) && dist[1] == 0.0
        @test isapprox(last(dist), ClimaViz.haversine_km(0.0, 0.0, 10.0, 0.0); rtol = 1e-6)
        # Capped at max_points, at least 2 samples
        @test length(first(ClimaViz.transect_points(-180.0, -90.0, 180.0, 90.0, lon_grid, lat_grid; max_points = 50))) == 50
        @test length(first(ClimaViz.transect_points(0.0, 0.0, 0.0, 0.0, lon_grid, lat_grid))) == 2
    end

    @testset "nearest_lon_index wraps around" begin
        grid_0_360 = collect(0.0:10.0:350.0)
        @test grid_0_360[ClimaViz.nearest_lon_index(grid_0_360, -10.0)] == 350.0
        @test grid_0_360[ClimaViz.nearest_lon_index(grid_0_360, 178.0)] == 180.0
        grid_pm = collect(-180.0:10.0:170.0)
        @test grid_pm[ClimaViz.nearest_lon_index(grid_pm, 179.0)] == -180.0
    end

    @testset "transect_values" begin
        lon = [0.0, 1.0, 2.0]
        lat = [10.0, 11.0]
        time = [0.0, 1.0]
        # 4D (time, lon, lat, z) with z stored descending: values encode indices.
        z = [-1.0, -2.0, -3.0]
        data4 = [100 * t + 10 * i + j + 0.1 * k for t in 1:2, i in 1:3, j in 1:2, k in 1:3]
        var4 = ClimaAnalysis.OutputVar(
            Dict{String, Any}("short_name" => "tsoil"),
            OrderedDict("time" => time, "lon" => lon, "lat" => lat, "z" => z),
            Dict{String, Dict}(),
            data4,
        )
        zs, vals = ClimaViz.transect_values(var4, [0.1, 1.9], [10.2, 10.9])
        @test zs == [-3.0, -2.0, -1.0]  # sorted ascending
        @test size(vals) == (2, 3, 2)
        # point 2 → (lon idx 3, lat idx 2); level -3 is original k = 3; time 2
        @test vals[2, 1, 2] ≈ 200 + 30 + 2 + 0.3
        @test vals[1, 3, 1] ≈ 100 + 10 + 1 + 0.1

        # 3D (lon, lat, time): level dimension of length 1, no zs
        data3 = [10 * i + j + 100 * t for i in 1:3, j in 1:2, t in 1:2]
        var3 = ClimaAnalysis.OutputVar(
            Dict{String, Any}("short_name" => "gpp"),
            OrderedDict("lon" => lon, "lat" => lat, "time" => time),
            Dict{String, Dict}(),
            data3,
        )
        zs3, vals3 = ClimaViz.transect_values(var3, [2.0], [10.0])
        @test isempty(zs3)
        @test size(vals3) == (1, 1, 2)
        @test vec(vals3) == [131.0, 231.0]
    end
end
