using RecurrenceAnalysis, SparseArrays, Test

@testset "Recurrence point coordinates" begin
    R = sparse([2, 1, 2], [1, 2, 3], trues(3), 2, 3)
    @test coordinates(R) == ([1, 2, 3], [2, 1, 2])
end

@testset "Recurrence plot grayscale" begin
    R = sparse([2, 1, 2], [1, 2, 3], trues(3), 2, 3)
    @test grayscale(R) == [1.0 0.0; 0.0 1.0; 1.0 0.0]
    @test grayscale(R, (UInt8(0), UInt8(255))) ==
          UInt8[255 0; 0 255; 255 0]
end

@testset "Text recurrence plot" begin
    R = sparse([1, 2, 3], [1, 2, 3], trues(3), 3, 3)
    buffer = IOBuffer()
    io = IOContext(buffer, :displaysize => (24, 80), :color => false)
    plot = recurrenceplot(io, R; minh = 5, ascii = true)
    show(io, MIME"text/plain"(), plot)
    rendered = String(take!(buffer))
    @test occursin(summary(R), rendered)
    @test occursin(r"\+-+\+", rendered) # ASCII canvas border, excluding labels
end
