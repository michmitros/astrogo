.PHONY: test coverage cover fmt

test:
	go test ./...

coverage:
	go test -coverprofile=coverage.out ./...
	@total=$$(go tool cover -func=coverage.out | awk '/^total:/ {print $$3}' | tr -d '%'); \
	echo "Total coverage: $${total}%"

cover: coverage

fmt:
	go fmt ./...

